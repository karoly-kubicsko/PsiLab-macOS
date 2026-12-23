//
//  MethodsView.swift
//  PsiLab
//
//  Methods tab: the detailed results of the methods, one page each (the tabs of versions 3.0 and 4.0,
//  combined so that the window keeps six tabs), and (7.0) the molecular orbitals; (25.0) first the
//  Analytic page: the hydrogen atom solved exactly (27.0: the hydrogen-like ions and H₂⁺ too).
//  29.0: Møller–Plesset, configuration interaction and quadratic configuration interaction have pages:
//  Analytic | Hartree–Fock | Møller–Plesset | Configuration interaction | Quadratic configuration
//  interaction | Coupled cluster | Full-CI | Orbitals.
//

import SwiftUI

struct MethodsView: View {
    @Bindable var model: AppModel

    var body: some View {
        VStack(spacing: 0) {
            // 29.0: the full names if the window has the room (a smaller control before shorter names),
            // else the usual abbreviations, whose tooltips are the full names
            ViewThatFits(in: .horizontal) {
                MethodTabs(selection: $model.methodsPage)
                MethodTabs(selection: $model.methodsPage, small: true)
                MethodTabs(selection: $model.methodsPage, abbreviated: [.configurationInteraction, .quadraticCI])
                MethodTabs(selection: $model.methodsPage, abbreviated: MethodsPage.allCases)
            }
            .padding(.horizontal, 12)
            .padding(.top, 10)
            .padding(.bottom, 4)
            .accessibilityLabel("Method page")

            // 26.0: the page fills the rest of the tab, so that the switch above stays at the top
            // (a page without a result, a ContentUnavailableView, centred the whole stack)
            Group {
                switch model.methodsPage {
                case .analytic:
                    // 27.0: H₂⁺ (one electron, two protons) or a hydrogen-like atom (H, He⁺, …)
                    if model.analyticShowsH2Plus {
                        H2PlusAnalyticView(model: model)
                    } else {
                        HydrogenAnalyticView(model: model)
                    }
                case .hartreeFock:
                    HartreeFockView(model: model)
                case .mollerPlesset, .configurationInteraction, .quadraticCI:
                    CorrelatedMethodView(model: model, page: model.methodsPage)
                case .coupledCluster:
                    CoupledClusterView(model: model)
                case .fullCI:
                    FullCIView(model: model)
                case .orbitals:
                    OrbitalsView(model: model)
                }
            }
            .frame(maxWidth: .infinity, maxHeight: .infinity)
        }
    }
}

/// 29.0: the switch of the Methods pages, a segmented control whose segments are as wide as their names
/// (SwiftUI's segmented picker gives every segment the width of the longest name).
private struct MethodTabs: NSViewRepresentable {
    @Binding var selection: MethodsPage
    var small = false
    var abbreviated: [MethodsPage] = []

    func makeCoordinator() -> Coordinator { Coordinator() }

    func makeNSView(context: Context) -> NSSegmentedControl {
        let pages = MethodsPage.allCases
        let control = NSSegmentedControl(labels: pages.map { abbreviated.contains($0) ? $0.abbreviation : $0.rawValue },
                                         trackingMode: .selectOne, target: context.coordinator,
                                         action: #selector(Coordinator.changed(_:)))
        control.segmentDistribution = .fit
        control.controlSize = small ? .small : .regular
        control.font = .systemFont(ofSize: NSFont.systemFontSize(for: control.controlSize))
        for (k, page) in pages.enumerated() where abbreviated.contains(page) && page.abbreviation != page.rawValue {
            control.setToolTip(page.rawValue, forSegment: k)
        }
        return control
    }

    func updateNSView(_ control: NSSegmentedControl, context: Context) {
        context.coordinator.select = { selection = $0 }
        let k = MethodsPage.allCases.firstIndex(of: selection) ?? 0
        if control.selectedSegment != k { control.selectedSegment = k }
    }

    func sizeThatFits(_ proposal: ProposedViewSize, nsView: NSSegmentedControl, context: Context) -> CGSize? {
        nsView.intrinsicContentSize
    }

    final class Coordinator: NSObject {
        var select: (MethodsPage) -> Void = { _ in }

        @objc func changed(_ sender: NSSegmentedControl) {
            guard MethodsPage.allCases.indices.contains(sender.selectedSegment) else { return }
            select(MethodsPage.allCases[sender.selectedSegment])
        }
    }
}
