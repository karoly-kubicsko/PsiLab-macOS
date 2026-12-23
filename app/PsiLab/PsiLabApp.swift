//
//  PsiLabApp.swift
//  PsiLab
//
//  App entry point and menu commands.
//
//  23.0: every window, and every tab of a window (View ▸ Show Tab Bar, the + of the tab bar,
//  File ▸ New Tab), has its own model (AppModel with its NuclearModel): one tab can show an
//  electronic-structure calculation while another shows a nuclear-motion calculation, or two
//  nuclear-motion calculations side by side, each with its own inputs, results and running job.
//  The menu commands act on the model of the focused window or tab (@FocusedValue). 22.0 and
//  earlier had one model for the app, so a new tab showed the same calculation as the first.
//

import SwiftUI
import AppKit

@main
struct PsiLabApp: App {
    var body: some Scene {
        WindowGroup(id: PsiLabWindow.id) {
            PsiLabWindow()
        }
        .defaultSize(width: 1180, height: 760)
        .commands {
            PsiLabCommands()
        }
    }
}

/// 23.0: the model of the focused window or tab, for the menu commands.
struct AppModelFocusedKey: FocusedValueKey {
    typealias Value = AppModel
}

extension FocusedValues {
    var appModel: AppModel? {
        get { self[AppModelFocusedKey.self] }
        set { self[AppModelFocusedKey.self] = newValue }
    }
}

/// 23.0: the content of a window or tab with its own model. The model is created once, when the
/// window appears (an initial value of @State would be built again whenever SwiftUI recreates this
/// view, and AppModel reads the startup examples).
struct PsiLabWindow: View {
    static let id = "psilab"
    @State private var model: AppModel?

    var body: some View {
        Group {
            if let model {
                ContentView(model: model)
                    .focusedSceneValue(\.appModel, model)
            } else {
                Color.clear
            }
        }
        .frame(minWidth: 1000, minHeight: 640)
        .onAppear {
            if model == nil { model = AppModel() }
        }
    }
}

/// The menu commands, for the model of the focused window or tab (disabled without one).
struct PsiLabCommands: Commands {
    @FocusedValue(\.appModel) private var focused: AppModel?
    @Environment(\.openWindow) private var openWindow

    var body: some Commands {
        // without a focused ΨLab window (all closed, or another window in front) every item but New
        // Window and New Tab is disabled; the placeholder model is never shown
        commands(focused ?? AppModel.placeholder, off: focused == nil)
    }

    /// 23.0: File ▸ New Tab: a new window with its own calculation, added as a tab of the front
    /// window (without one: a window of its own). The window appears after openWindow returns, so
    /// it is looked for for up to a second. (The first version sent the tab bar's + action,
    /// newWindowForTab:, through the responder chain; nothing answered it and a separate window
    /// opened, as the UI smoke test showed.)
    private func openTab() {
        let host = NSApp.keyWindow ?? NSApp.mainWindow
        let before = Set(NSApp.windows.map(ObjectIdentifier.init))
        openWindow(id: PsiLabWindow.id)
        guard let host else { return }
        Task { @MainActor in
            for _ in 0..<40 {
                if let window = NSApp.windows.first(where: { !before.contains(ObjectIdentifier($0)) && $0.canBecomeMain }) {
                    if window.tabGroup !== host.tabGroup || host.tabGroup == nil {
                        host.addTabbedWindow(window, ordered: .above)
                    }
                    window.makeKeyAndOrderFront(nil)
                    return
                }
                try? await Task.sleep(for: .milliseconds(25))
            }
        }
    }

    /// 24.0: File ▸ New Window: a window of its own, never a tab. openWindow alone let macOS add the
    /// new window as a tab of the front window (automatic window tabbing: the windows of a
    /// WindowGroup share a tabbing identifier, and with "Prefer tabs when opening documents" or a
    /// window already showing tabs AppKit tabs the next one in), so 23.0's New Window opened a tab.
    /// Automatic tabbing is switched off while the window opens, and should it still land in a tab
    /// group it is moved to a window of its own. Tabs stay available: File ▸ New Tab and the + of
    /// the tab bar.
    private func openSeparateWindow() {
        let before = Set(NSApp.windows.map(ObjectIdentifier.init))
        let automatic = NSWindow.allowsAutomaticWindowTabbing
        NSWindow.allowsAutomaticWindowTabbing = false
        openWindow(id: PsiLabWindow.id)
        Task { @MainActor in
            defer { NSWindow.allowsAutomaticWindowTabbing = automatic }
            for _ in 0..<40 {
                if let window = NSApp.windows.first(where: { !before.contains(ObjectIdentifier($0)) && $0.canBecomeMain }) {
                    if let group = window.tabGroup, group.windows.count > 1 {
                        window.moveTabToNewWindow(nil)
                    }
                    window.makeKeyAndOrderFront(nil)
                    return
                }
                try? await Task.sleep(for: .milliseconds(25))
            }
        }
    }

    @CommandsBuilder
    private func commands(_ model: AppModel, off: Bool) -> some Commands {
        // File > (23.0) New Window, New Tab, Open Structure File…, Open Output File… (13.0), Save
        // Optimised Geometry as XYZ… / as Gaussian Input… (13.0), Export Results as Text… (the
        // output file with its archive) / as JSON… / Potential Curve as Text…
        CommandGroup(replacing: .newItem) {
            // 23.0: a new window or a new tab of the front window, each with its own calculation
            Button("New Window") {
                openSeparateWindow()   // 24.0: never a tab (23.0 opened one)
            }
            .keyboardShortcut("n", modifiers: [.command])

            Button("New Tab") {
                openTab()
            }
            .keyboardShortcut("t", modifiers: [.command])

            Divider()

            // 9.0: a custom molecule from a structure file (kept in the molecule menu)
            Button("Open Structure File…") {
                model.openStructureFile()
            }
            .keyboardShortcut("o", modifiers: [.command])
            .disabled(off || model.isRunning || model.isScanning)

            // 13.0: an output file (archive section) or a JSON export, every tab restored; 22.0: also
            // nuclear-motion output files (the nuclear-motion tabs)
            Button("Open Output File…") {
                model.openOutputFile()
            }
            .keyboardShortcut("o", modifiers: [.command, .shift])
            .disabled(off || model.isRunning || model.isScanning || model.nuclear.isRunning)

            Divider()

            Button("Save Optimised Geometry in Molecule Menu") {
                model.saveOptimizedMolecule(select: false)
            }
            .disabled(off || model.optimizedMolecule == nil || model.optimizedMoleculeSaved)

            Button("Save Optimised Geometry as XYZ…") {
                if let m = model.optimizedMolecule { model.exportXYZ(m) }
            }
            .disabled(off || model.optimizedMolecule == nil)

            Button("Save Optimised Geometry as Gaussian Input…") {
                if let m = model.optimizedMolecule {
                    let level = model.gaussianLevel
                    model.exportGaussianInput(m, method: level.method, basis: level.basis, orbitals: level.orbitals)
                }
            }
            .disabled(off || model.optimizedMolecule == nil)

            Divider()

            Button("Export Results as Text…") {
                if model.calculation == .nuclear {
                    model.nuclear.exportText()   // 20.0: the nuclear-motion output file
                } else {
                    model.exportText()
                }
            }
            .keyboardShortcut("e", modifiers: [.command, .shift])
            .disabled(off || model.calculation == .nuclear ? model.nuclear.result == nil : !model.canExportOrCopy)

            // 21.0: the eigenvalues, eigenvectors and/or Gaussian start vector (a sheet chooses)
            Button("Export Eigenvalues and Eigenvectors…") {
                model.nuclear.showExportSheet = true
            }
            .disabled(off || model.calculation != .nuclear || model.nuclear.result?.exportId == nil)

            Button("Export Results as JSON…") {
                if model.calculation == .nuclear {
                    model.nuclear.exportJSON()   // 23.0: the nuclear-motion result (its archive)
                } else {
                    model.exportJSON()
                }
            }
            .keyboardShortcut("e", modifiers: [.command, .shift, .option])
            .disabled(off || (model.calculation == .nuclear ? model.nuclear.result == nil : !model.canExportOrCopy))

            Button("Export Potential Curve as Text…") {
                model.exportCurve()
            }
            .disabled(off || model.curvePoints.isEmpty)
        }

        // View > the tabs (⌘1 … ⌘6) and their pages. 29.0: in the order of the window; the pages follow
        // their tab. Methods: ⌥⇧⌘1 … ⌥⇧⌘8 (⇧⌘3, ⇧⌘4 and ⇧⌘5 are the screenshots of macOS).
        CommandGroup(before: .toolbar) {
            // 20.0: the kind of calculation (the switch at the top of the sidebar)
            Button("Electronic Structure Calculation") { model.calculation = .electronic }
                .keyboardShortcut("e", modifiers: [.command, .control])
                .disabled(off || model.isRunning || model.isScanning || model.nuclear.isRunning)
            Button("Nuclear-Motion Calculation") { model.calculation = .nuclear }
                .keyboardShortcut("n", modifiers: [.command, .control])
                .disabled(off || model.isRunning || model.isScanning || model.nuclear.isRunning)
            Divider()
            // 20.0: the electronic-structure tabs (disabled in the nuclear-motion interface)
            Group {
                Button("Summary") { model.show(.summary) }
                    .keyboardShortcut("1", modifiers: [.command])
                // 25.0: the analytic hydrogen atom (the opening window): its Summary page
                Button("Hydrogen Atom (Analytic)") {
                    model.chooseAnalytic()
                    model.show(.summary)
                }
                .disabled(model.isRunning || model.isScanning)
                .keyboardShortcut("1", modifiers: [.command, .option])
                // 27.0: H₂⁺ (Molecules ▸ H₂⁺ with the job "Exact solution …")
                Button("Hydrogen Molecule Ion H₂⁺ (Analytic)") {
                    model.chooseH2PlusExact()
                    model.show(.summary)
                }
                .disabled(model.isRunning || model.isScanning)
                .keyboardShortcut("2", modifiers: [.command, .option])
            }
            .disabled(off || model.calculation == .nuclear)
            Group {
                Button("Methods") { model.show(.methods) }
                    .keyboardShortcut("2", modifiers: [.command])
                ForEach(Array(MethodsPage.allCases.enumerated()), id: \.element) { k, page in
                    Button(page.rawValue) { model.show(.methods, methods: page) }
                        .keyboardShortcut(KeyEquivalent(Character("\(k + 1)")), modifiers: [.command, .option, .shift])
                }
            }
            .disabled(off || model.calculation == .nuclear)
            Group {
                Button("Optimisation") { model.show(.optimization) }
                    .keyboardShortcut("3", modifiers: [.command])
                Button("Frequencies") { model.show(.frequencies) }
                    .keyboardShortcut("4", modifiers: [.command])
                Button("Normal modes") { model.show(.frequencies, vibration: .normalModes) }
                    .keyboardShortcut("1", modifiers: [.command, .control])
                Button("Thermochemistry") { model.show(.frequencies, vibration: .thermochemistry) }
                    .keyboardShortcut("2", modifiers: [.command, .control])
                Button("Scan") { model.show(.potentialCurve) }
                    .keyboardShortcut("5", modifiers: [.command])
                Button("Relaxed scan") { model.show(.potentialCurve, scan: .relaxed) }
                    .keyboardShortcut("1", modifiers: [.command, .control, .option])
                Button("Potential curve") { model.show(.potentialCurve, scan: .potentialCurve) }
                    .keyboardShortcut("2", modifiers: [.command, .control, .option])
                Button("Output") { model.show(.output) }
                    .keyboardShortcut("6", modifiers: [.command])
            }
            .disabled(off || model.calculation == .nuclear)
            Divider()
            // 20.0: the nuclear-motion tabs
            Group {
                Button("Energy Levels") { model.nuclear.selectedTab = .levels }
                Button("Averaged Geometry") { model.nuclear.selectedTab = .expectation }
                Button("Matrix Structure") { model.nuclear.selectedTab = .matrix }
                Button("Eigenvectors") { model.nuclear.selectedTab = .eigenvectors }
                Button("Convergence") { model.nuclear.selectedTab = .convergence }
                Button("Nuclear-Motion Output") { model.nuclear.selectedTab = .output }
            }
            .disabled(off || model.calculation != .nuclear)
            Divider()
        }

        // Edit > Copy Summary as Text
        CommandGroup(after: .pasteboard) {
            Button("Copy Summary as Text") {
                model.copySummary()
            }
            .keyboardShortcut("c", modifiers: [.command, .shift])
            .disabled(off || !model.canExportOrCopy)
        }
    }
}
