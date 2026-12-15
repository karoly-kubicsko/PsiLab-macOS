// axtool: the accessibility queries of the UI smoke test (xcode/ci/ui_smoke.sh) in one process.
//
// 28.0 (review of 27.0, R-09): the smoke test asked System Events for the "entire contents" of the
// window and then for the role and value of every element, one Apple Event each. A tab with charts
// (every mark is an element) took more than 90 s, so 22-26 text dumps per run were killed and left
// empty, and scroll_shot (which walked the tree twice) timed out in 12-13 of its 14 calls. This
// tool reads the same tree with the accessibility API in-process (AXUIElement) and limits the
// search of `scroll` to the scroll area of the content pane.
//
// Usage (the target is the running ΨLab, bundle identifier org.psilab.PsiLab; its front window):
//   axtool trusted                       exit 0 if this process may use the accessibility API
//   axtool text [--press NAME] [--delay S] [--all-windows]
//                                        the static texts of the window, one per line, in the order
//                                        of System Events' "entire contents" (depth first); with
//                                        --press, first press the control NAME (as tab.applescript);
//                                        28.0 (B8): with --all-windows, of every window of ΨLab (an
//                                        alert shown as a window of its own as well as a sheet)
//   axtool tree                          role | title | description of every element but static text
//   axtool layout                        the window frame and the frames of the tab buttons,
//                                        segmented controls, pop-up buttons and menu buttons
//   axtool press NAME [ROLE ...]         press the first control whose title or description is NAME
//                                        (a control with neither: whose label is NAME, see label(of:))
//   axtool press-after-popup NAME        press the first button after the pop-up button NAME
//   axtool popup NAME ITEM               choose the menu item ITEM of the pop-up button NAME
//                                        (press, press-after-popup and popup wait up to 10 s for NAME)
//   axtool enabled NAME [ROLE ...]       28.0 (B8): "ENABLED yes" or "ENABLED no": the AXEnabled attribute
//                                        of the first control NAME (found as for press, waits up to 10 s)
//   axtool scroll TEXT                   scroll the content pane until the static text TEXT is fully in
//                                        view (28.0, B8: verified, see the scroll command below)
//   axtool textarea [MAXCHARS]           the value of the first text area (the output file)
//
// Exit status: 0 done; 2 usage; 3 not found; 4 found but not verified fully in view; 5 time limit
// (AXTOOL_SECONDS, default 50 s); 6 no ΨLab process or window; 7 not trusted for accessibility.

import AppKit
import ApplicationServices
import Foundation

setvbuf(stdout, nil, _IOLBF, 0)

let bundleID = "org.psilab.PsiLab"
let limitSeconds = Double(ProcessInfo.processInfo.environment["AXTOOL_SECONDS"] ?? "") ?? 50
let deadline = Date().addingTimeInterval(limitSeconds)

func die(_ message: String, _ code: Int32) -> Never {
    print(message)
    FileHandle.standardError.write(("axtool: " + message + "\n").data(using: .utf8)!)
    exit(code)
}

// MARK: attributes

let kRole = kAXRoleAttribute as String
let kValue = kAXValueAttribute as String
let kTitle = kAXTitleAttribute as String
let kDescription = kAXDescriptionAttribute as String
let kChildren = kAXChildrenAttribute as String

func attribute(_ e: AXUIElement, _ name: String) -> AnyObject? {
    var v: AnyObject?
    return AXUIElementCopyAttributeValue(e, name as CFString, &v) == .success ? v : nil
}

func text(of v: AnyObject?) -> String {
    guard let v = v else { return "" }
    if let s = v as? String { return s }
    if let a = v as? NSAttributedString { return a.string }
    if let n = v as? NSNumber { return n.stringValue }
    return ""
}

func elements(of v: AnyObject?) -> [AXUIElement] {
    guard let v = v, CFGetTypeID(v) == CFArrayGetTypeID() else { return [] }
    return (v as? [AXUIElement]) ?? []
}

func element(of v: AnyObject?) -> AXUIElement? {
    guard let v = v, CFGetTypeID(v) == AXUIElementGetTypeID() else { return nil }
    return (v as! AXUIElement)
}

func frame(_ e: AXUIElement) -> CGRect? {
    guard let p = attribute(e, kAXPositionAttribute as String), let s = attribute(e, kAXSizeAttribute as String),
          CFGetTypeID(p) == AXValueGetTypeID(), CFGetTypeID(s) == AXValueGetTypeID() else { return nil }
    var point = CGPoint.zero
    var size = CGSize.zero
    guard AXValueGetValue(p as! AXValue, .cgPoint, &point), AXValueGetValue(s as! AXValue, .cgSize, &size) else { return nil }
    return CGRect(origin: point, size: size)
}

struct Info {
    let e: AXUIElement
    let role: String
    let value: String
    let title: String
    let description: String
    let children: [AXUIElement]
}

/// Role, value, title, description and children of one element in one request.
func info(_ e: AXUIElement) -> Info {
    let names = [kRole, kValue, kTitle, kDescription, kChildren]
    var values: CFArray?
    var got: [AnyObject?] = names.map { _ in nil }
    if AXUIElementCopyMultipleAttributeValues(e, names as CFArray, AXCopyMultipleAttributeOptions(rawValue: 0), &values) == .success,
       let array = values as? [AnyObject], array.count == names.count {
        got = array.map { v -> AnyObject? in
            if CFGetTypeID(v) == AXValueGetTypeID(), AXValueGetType(v as! AXValue) == .axError { return nil }
            if v is NSNull { return nil }
            return v
        }
    } else {
        got = names.map { attribute(e, $0) }
    }
    return Info(e: e, role: text(of: got[0]), value: text(of: got[1]), title: text(of: got[2]),
                description: text(of: got[3]), children: elements(of: got[4]))
}

var visited = 0

/// Depth first in the order of the children (as System Events' "entire contents", without the root).
/// `visit` returns false to stop; `into` says whether the children of an element are visited.
func walk(_ root: AXUIElement, into: (Info) -> Bool = { _ in true }, _ visit: (Info) -> Bool) {
    var stack: [AXUIElement] = info(root).children.reversed()
    while let e = stack.popLast() {
        if Date() > deadline { die("TIME LIMIT: stopped after \(visited) elements (\(Int(limitSeconds)) s)", 5) }
        let i = info(e)
        visited += 1
        if !visit(i) { return }
        if into(i) { stack.append(contentsOf: i.children.reversed()) }
    }
}

// MARK: the application and its window

func psilab() -> (NSRunningApplication, AXUIElement) {
    var apps = NSRunningApplication.runningApplications(withBundleIdentifier: bundleID)
    if apps.isEmpty { apps = NSWorkspace.shared.runningApplications.filter { $0.localizedName == "ΨLab" } }
    guard let app = apps.max(by: { ($0.launchDate ?? .distantPast) < ($1.launchDate ?? .distantPast) }) else {
        die("NO ΨLab PROCESS", 6)
    }
    return (app, AXUIElementCreateApplication(app.processIdentifier))
}

func bringToFront(_ app: NSRunningApplication, _ ax: AXUIElement) {
    _ = AXUIElementSetAttributeValue(ax, kAXFrontmostAttribute as CFString, kCFBooleanTrue)
    app.activate()
}

func frontWindow(_ ax: AXUIElement) -> AXUIElement {
    for name in [kAXFocusedWindowAttribute as String, kAXMainWindowAttribute as String] {
        if let w = element(of: attribute(ax, name)) { return w }
    }
    if let w = elements(of: attribute(ax, kAXWindowsAttribute as String)).first { return w }
    die("NO ΨLab WINDOW", 6)
}

func named(_ i: Info, _ name: String) -> Bool { i.title == name || i.description == name }

let notControls: Set<String> = ["AXStaticText", "AXImage", "AXGroup", "AXScrollArea"]

/// A short static text of the window with its frame: a candidate label of a control.
struct Label { let text: String; let frame: CGRect }

func labels(_ window: AXUIElement) -> [Label] {
    var out: [Label] = []
    walk(window) { i in
        if i.role == "AXStaticText", !i.value.isEmpty, i.value.count <= 80, let f = frame(i.e) {
            out.append(Label(text: i.value, frame: f))
        }
        return true
    }
    return out
}

/// The label of a control that has neither a title nor a description (the pop-up buttons of the
/// sidebar's form rows: "Basis set", "Method", "Step (Å)"; System Events reported this label as the
/// control's name): the value of its AXTitleUIElement, else the nearest static text on the same row
/// to its left, else the nearest static text at most 40 points above it.
func label(of i: Info, _ all: [Label]) -> String {
    if let t = element(of: attribute(i.e, kAXTitleUIElementAttribute as String)) {
        let v = text(of: attribute(t, kValue))
        if !v.isEmpty { return v }
    }
    guard let c = frame(i.e) else { return "" }
    let row = all.filter { abs($0.frame.midY - c.midY) <= max(6, c.height / 2) && $0.frame.maxX <= c.minX + 4 }
    if let l = row.min(by: { c.minX - $0.frame.maxX < c.minX - $1.frame.maxX }) { return l.text }
    // a section header above the row (left-aligned in the sidebar, the pop-up button at the right)
    let above = all.filter { $0.frame.maxY <= c.minY + 2 && c.minY - $0.frame.maxY <= 40 && $0.frame.minX < c.maxX }
    if let l = above.min(by: { c.minY - $0.frame.maxY < c.minY - $1.frame.maxY }) { return l.text }
    return ""
}

/// The first control named `name` (title or description; for a control with neither, its label),
/// optionally of one of `roles`. A control that is not there yet (the sidebar is rebuilt after a
/// change of the molecule: the H atom has no basis-set pop-up) is looked for again for up to
/// `wait` seconds.
func findControl(_ window: AXUIElement, _ name: String, roles: [String] = [], wait: Double = 0) -> Info? {
    let until = Date().addingTimeInterval(wait)
    while true {
        var found: Info?
        var unnamed: [Info] = []
        walk(window) { i in
            let roleOK = roles.isEmpty ? !notControls.contains(i.role) : roles.contains(i.role)
            if roleOK && named(i, name) { found = i; return false }
            if roleOK && i.title.isEmpty && i.description.isEmpty && i.role != "AXStaticText" { unnamed.append(i) }
            return true
        }
        if let f = found { return f }
        if !unnamed.isEmpty {
            let all = labels(window)
            if let f = unnamed.first(where: { label(of: $0, all) == name }) {
                // on standard error: the callers match the first line of standard output (CLICKED, SELECTED)
                FileHandle.standardError.write("axtool: \(f.role) found by its label \"\(name)\"\n".data(using: .utf8)!)
                return f
            }
        }
        if Date() >= until { return nil }
        Thread.sleep(forTimeInterval: 0.5)
    }
}

func press(_ i: Info) -> AXError {
    AXUIElementPerformAction(i.e, kAXPressAction as CFString)
}

// MARK: commands

func usage() -> Never {
    die("usage: axtool trusted | text [--press NAME] [--delay S] [--all-windows] | tree | layout | "
        + "press NAME [ROLE ...] | press-after-popup NAME | popup NAME ITEM | enabled NAME [ROLE ...] | "
        + "scroll TEXT | textarea [MAXCHARS]", 2)
}

var args = Array(CommandLine.arguments.dropFirst())
guard let command = args.first else { usage() }
args.removeFirst()

// The global messaging timeout: one slow answer must not use up the whole time limit.
AXUIElementSetMessagingTimeout(AXUIElementCreateSystemWide(), 5)

if command == "trusted" {
    let ok = AXIsProcessTrusted()
    print("accessibility: \(ok ? "trusted" : "NOT trusted") (\(CommandLine.arguments[0]))")
    exit(ok ? 0 : 7)
}
guard AXIsProcessTrusted() else { die("NOT TRUSTED for accessibility", 7) }

let (app, ax) = psilab()

switch command {
case "text":
    var pressName: String?
    var delay = 2.0
    var allWindows = false
    var k = 0
    while k < args.count {
        if args[k] == "--press", k + 1 < args.count { pressName = args[k + 1]; k += 2 }
        else if args[k] == "--delay", k + 1 < args.count { delay = Double(args[k + 1]) ?? 2; k += 2 }
        else if args[k] == "--all-windows" { allWindows = true; k += 1 }
        else { usage() }
    }
    bringToFront(app, ax)
    var status: Int32 = 0
    var out = ""
    if let name = pressName, !name.isEmpty {
        if let c = findControl(frontWindow(ax), name) {
            let err = press(c)
            out += "CLICKED \(c.role) | \(c.title) | \(c.description)\(err == .success ? "" : " (AXPress: AXError \(err.rawValue))")\n"
            if err != .success { status = 3 }
        } else {
            out += "NOT FOUND: \(name)\n"
            status = 3
        }
    }
    Thread.sleep(forTimeInterval: delay)
    // 28.0 (B8): --all-windows reads every window of ΨLab, the front window first (an alert of the app
    // is a sheet of its window or a window of its own); each window starts with a line "WINDOW: title"
    var windows = [frontWindow(ax)]
    if allWindows {
        for w in elements(of: attribute(ax, kAXWindowsAttribute as String)) where !windows.contains(where: { CFEqual($0, w) }) {
            windows.append(w)
        }
    }
    for w in windows {
        if allWindows { out += "WINDOW: \(text(of: attribute(w, kTitle))) (\(text(of: attribute(w, kRole))))\n" }
        walk(w) { i in
            if i.role == "AXStaticText" { out += i.value + "\n" }
            return true
        }
    }
    print(out, terminator: "")
    exit(status)

case "tree":
    var out = ""
    walk(frontWindow(ax)) { i in
        if i.role != "AXStaticText" { out += "\(i.role) | \(i.title) | \(i.description)\n" }
        return true
    }
    print(out, terminator: "")

case "layout":
    let w = frontWindow(ax)
    var out = ""
    if let f = frame(w) {
        out += "WINDOW x \(Int(f.minX)) y \(Int(f.minY)) width \(Int(f.width)) height \(Int(f.height))\n"
    }
    let roles: Set<String> = ["AXRadioButton", "AXTabGroup", "AXMenuButton", "AXPopUpButton"]
    walk(w) { i in
        if roles.contains(i.role), let f = frame(i.e) {
            out += "\(i.role) | \(i.title) | \(i.description) | x \(Int(f.minX)) y \(Int(f.minY)) w \(Int(f.width)) h \(Int(f.height))\n"
        }
        return true
    }
    print(out, terminator: "")

case "press":
    guard let name = args.first else { usage() }
    bringToFront(app, ax)
    guard let c = findControl(frontWindow(ax), name, roles: Array(args.dropFirst()), wait: 10) else {
        die("NOT FOUND: \(name) (looked for 10 s)", 3)
    }
    let err = press(c)
    guard err == .success else { die("NOT PRESSED: \(c.role) | \(name) (AXError \(err.rawValue))", 3) }
    print("CLICKED \(c.role) | \(c.title) | \(c.description)")

case "press-after-popup":
    guard let name = args.first else { usage() }
    bringToFront(app, ax)
    let w = frontWindow(ax)
    guard let p = findControl(w, name, roles: ["AXPopUpButton"], wait: 10) else {
        die("NOT FOUND: pop-up button \(name) (looked for 10 s)", 3)
    }
    var seen = false
    var target: Info?
    walk(w) { i in
        if CFEqual(i.e, p.e) { seen = true }
        else if seen && i.role == "AXButton" { target = i; return false }
        return true
    }
    guard let b = target else { die("NOT FOUND: button after the pop-up button \(name)", 3) }
    let err = press(b)
    guard err == .success else { die("NOT PRESSED: button after \(name) (AXError \(err.rawValue))", 3) }
    print("CLICKED button after \(name) pop-up")

case "popup":
    guard args.count == 2 else { usage() }
    let (name, item) = (args[0], args[1])
    bringToFront(app, ax)
    guard let p = findControl(frontWindow(ax), name, roles: ["AXPopUpButton", "AXMenuButton"], wait: 10) else {
        die("NOT FOUND: \(name) (looked for 10 s)", 3)
    }
    _ = press(p)
    Thread.sleep(forTimeInterval: 1)
    var menuItem: Info?
    var menus: [AXUIElement] = []
    for c in info(p.e).children where info(c).role == "AXMenu" { menus.append(c) }
    for m in menus {
        walk(m) { i in
            if i.role == "AXMenuItem" && i.title == item { menuItem = i; return false }
            return true
        }
        if menuItem != nil { break }
    }
    guard let mi = menuItem else {
        for m in menus { _ = AXUIElementPerformAction(m, kAXCancelAction as CFString) }
        die("NOT FOUND: menu item \(item) of \(name) (\(menus.count) menus)", 3)
    }
    let err = press(mi)
    guard err == .success else { die("NOT PRESSED: \(item) in \(name) (AXError \(err.rawValue))", 3) }
    print("SELECTED \(item) in \(name)")

case "enabled":
    // 28.0 (B8, OI-32): whether a control is enabled (the Run button is disabled while the inputs have a
    // problem); found as for press
    guard let name = args.first else { usage() }
    guard let c = findControl(frontWindow(ax), name, roles: Array(args.dropFirst()), wait: 10) else {
        die("NOT FOUND: \(name) (looked for 10 s)", 3)
    }
    guard let on = attribute(c.e, kAXEnabledAttribute as String) as? NSNumber else {
        die("NO AXEnabled: \(c.role) | \(c.title) | \(c.description)", 3)
    }
    print("ENABLED \(on.boolValue ? "yes" : "no") | \(c.role) | \(c.title) | \(c.description)")

case "scroll":
    // 28.0 (B8, OI-33): the text must be verified fully in view, whichever way it was scrolled there. Until
    // B8 a text partly in view at the end of the scrolling was accepted ("partly in view, as far as the
    // pane scrolls"), and in view meant only that its top lay in the pane. The "diag:" lines record what
    // each attempt did (the evidence for OI-33: why AXScrollToVisible does not scroll on the runners).
    guard let target = args.first else { usage() }
    bringToFront(app, ax)
    let w = frontWindow(ax)
    // The scroll areas of the window, without entering one: the content pane is the largest.
    var areas: [(AXUIElement, CGRect)] = []
    walk(w, into: { $0.role != "AXScrollArea" }) { i in
        if i.role == "AXScrollArea", let f = frame(i.e), f.width > 0, f.height > 0 { areas.append((i.e, f)) }
        return true
    }
    guard let pane = areas.max(by: { $0.1.width * $0.1.height < $1.1.width * $1.1.height }) else {
        die("NOT FOUND: no scroll area in the window", 3)
    }
    let pf = pane.1
    let paneText = "content pane: scroll area x \(Int(pf.minX)) y \(Int(pf.minY)) w \(Int(pf.width)) h \(Int(pf.height)) "
        + "(the largest of \(areas.count))"
    // The text inside the content pane only: an exact match first, else a static text containing it.
    var found: Info?
    var contains: Info?
    let before = visited
    walk(pane.0) { i in
        if i.role == "AXStaticText" {
            if i.value == target { found = i; return false }
            if contains == nil && i.value.contains(target) { contains = i }
        }
        return true
    }
    let searched = visited - before
    guard let t = found ?? contains else {
        die("NOT FOUND: \"\(target)\" in the content pane (\(searched) elements searched; \(paneText))", 3)
    }
    let how = found != nil ? "" : " (a text containing it)"

    // The part of the pane that is on the screen: the pane within the window and within the screen's
    // visible frame (without the menu bar and the Dock), in accessibility coordinates (origin top left).
    var visible = pf
    if let wf = frame(w) { visible = visible.intersection(wf) }
    if let screen = NSScreen.screens.first {
        let vf = screen.visibleFrame
        visible = visible.intersection(CGRect(x: vf.minX, y: screen.frame.maxY - vf.maxY, width: vf.width, height: vf.height))
    }
    func rect(_ r: CGRect?) -> String {
        guard let r, !r.isNull else { return "no frame" }
        return "x \(Int(r.minX)) y \(Int(r.minY)) w \(Int(r.width)) h \(Int(r.height))"
    }
    let systemWide = AXUIElementCreateSystemWide()
    func parent(_ e: AXUIElement) -> AXUIElement? { element(of: attribute(e, kAXParentAttribute as String)) }
    func pid(_ e: AXUIElement) -> pid_t {
        var p: pid_t = 0
        _ = AXUIElementGetPid(e, &p)
        return p
    }
    /// The element on top at a point of the screen (any application: the Dock, a menu, ΨLab).
    func hit(_ p: CGPoint) -> AXUIElement? {
        var e: AXUIElement?
        return AXUIElementCopyElementAtPosition(systemWide, Float(p.x), Float(p.y), &e) == .success ? e : nil
    }
    func isInside(_ e: AXUIElement, _ ancestor: AXUIElement) -> Bool {
        var cur: AXUIElement? = e
        var n = 0
        while let c = cur, n < 80 {
            if CFEqual(c, ancestor) { return true }
            cur = parent(c)
            n += 1
        }
        return false
    }
    func describe(_ e: AXUIElement?) -> String {
        guard let e else { return "nothing" }
        let i = info(e)
        var name = i.value.isEmpty ? (i.description.isEmpty ? i.title : i.description) : i.value
        if name.count > 40 { name = String(name.prefix(40)) + "…" }
        let owner = pid(e) == app.processIdentifier ? "ΨLab" : "pid \(pid(e))"
        return "\(i.role) \"\(name)\" (\(owner)\(CFEqual(e, t.e) ? ", the text itself" : ""))"
    }
    func actions(_ e: AXUIElement) -> [String] {
        var names: CFArray?
        guard AXUIElementCopyActionNames(e, &names) == .success, let list = names as? [String] else { return [] }
        return list
    }
    func top() -> CGFloat? { frame(t.e)?.minY }
    let bar = element(of: attribute(pane.0, kAXVerticalScrollBarAttribute as String))
    func barValue() -> Double? {
        guard let bar, let v = attribute(bar, kValue) as? NSNumber else { return nil }
        return v.doubleValue
    }
    func state() -> String {
        "text \(rect(frame(t.e))), scroll bar \(barValue().map { String(format: "%.4f", $0) } ?? "?")"
    }
    /// Fully in view: the text's frame lies vertically inside the visible part of the pane, its left edge
    /// is on the screen, and the element on top at a point of the text (30 pt from its left edge, on its
    /// middle line) is ΨLab's and lies in the content pane (not the controls above the pane, the sidebar,
    /// the Dock or a menu).
    func verify() -> (ok: Bool, text: String) {
        guard let f = frame(t.e) else { return (false, "the text has no frame") }
        let vertical = f.minY >= visible.minY - 0.5 && f.maxY <= visible.maxY + 0.5
        let left = f.minX >= visible.minX - 0.5 && f.minX <= visible.maxX - 10
        let p = CGPoint(x: min(f.minX + min(30, f.width / 2), visible.maxX - 2), y: f.midY)
        let h = hit(p)
        let onTop = h.map { pid($0) == app.processIdentifier && isInside($0, pane.0) } ?? false
        var problems: [String] = []
        if !vertical { problems.append(f.minY < visible.minY ? "its top is \(Int(visible.minY - f.minY)) pt above the visible pane"
                                                              : "its bottom is \(Int(f.maxY - visible.maxY)) pt below the visible pane") }
        if !left { problems.append("its left edge is off the screen") }
        if !onTop { problems.append("the element on top there is not in the pane") }
        let where_ = "text y \(Int(f.minY))…\(Int(f.maxY)) x \(Int(f.minX)), visible pane y \(Int(visible.minY))…\(Int(visible.maxY)) "
            + "x \(Int(visible.minX))…\(Int(visible.maxX)); on top at (\(Int(p.x)), \(Int(p.y))): \(describe(h))"
        return (problems.isEmpty, (problems.isEmpty ? "" : problems.joined(separator: ", ") + "; ") + where_)
    }
    func succeed(_ method: String, _ note: String) -> Never {
        print("SCROLLED (\(method)) to \"\(target)\"\(how); verified fully in view: \(verify().text)\(note); \(paneText)")
        exit(0)
    }
    /// Waits up to `seconds` for the text to be fully in view (an animated scroll), printing every change.
    func settle(_ seconds: Double, _ label: String) -> Bool {
        let start = Date()
        var last = state()
        print("diag: \(label): \(last)")
        while Date().timeIntervalSince(start) < seconds {
            if verify().ok { return true }
            Thread.sleep(forTimeInterval: 0.25)
            let s = state()
            if s != last {
                print("diag: \(label), \(String(format: "%.2f", Date().timeIntervalSince(start))) s later: \(s)")
                last = s
            }
        }
        return verify().ok
    }

    // The evidence: what the text offers, the elements between it and the pane, where everything is.
    var ancestors: [AXUIElement] = []
    var cur = parent(t.e)
    while let c = cur, !CFEqual(c, pane.0), ancestors.count < 12 {
        ancestors.append(c)
        cur = parent(c)
    }
    let reachesPane = cur.map { CFEqual($0, pane.0) } ?? false
    print("diag: \"\(target)\"\(how): actions [\(actions(t.e).joined(separator: ", "))]; \(state())")
    print("diag: parents up to the pane\(reachesPane ? "" : " (the pane not reached)"): "
          + ancestors.map { a in "\(info(a).role) \(rect(frame(a))) [\(actions(a).joined(separator: ", "))]" }.joined(separator: " < "))
    print("diag: visible pane \(rect(visible)) (\(paneText)); window \(rect(frame(w))); "
          + "pane actions [\(actions(pane.0).joined(separator: ", "))]; scroll bar \(bar == nil ? "none" : "present")")
    let first = verify()
    print("diag: before scrolling: \(first.text)")
    if first.ok { print("IN VIEW already: \"\(target)\"\(how); verified fully in view: \(first.text); \(paneText)"); exit(0) }

    // 1. AXScrollToVisible on the text (27.0 swallowed its error with `try`), then on its nearest parents
    let err = AXUIElementPerformAction(t.e, "AXScrollToVisible" as CFString)
    print("diag: AXScrollToVisible on the text: AXError \(err.rawValue)")
    if err == .success && settle(3, "after AXScrollToVisible on the text") { succeed("AXScrollToVisible", "") }
    let why = err == .success ? "AXScrollToVisible returned success but the text did not come fully into view"
                              : "AXScrollToVisible failed with AXError \(err.rawValue)"
    print("AXScrollToVisible: \(why)")
    for (k, a) in ancestors.prefix(3).enumerated() {
        let e = AXUIElementPerformAction(a, "AXScrollToVisible" as CFString)
        print("diag: AXScrollToVisible on parent \(k + 1) (\(info(a).role)): AXError \(e.rawValue)")
        if e == .success && settle(1.5, "after AXScrollToVisible on parent \(k + 1)") {
            succeed("AXScrollToVisible on parent \(k + 1), \(info(a).role)", "; \(why)")
        }
    }
    // 2. The vertical scroll bar of the content pane: its value set so that the text's top comes 16 pt
    // below the top of the visible pane; the first guess from the height of the content, then corrected
    // from the measured movement of the text (secant), at most 6 times
    let goal = Double(visible.minY) + 16
    if let bar {
        var content = CGRect.null
        for c in info(pane.0).children where info(c).role != "AXScrollBar" {
            if let f = frame(c) { content = content.union(f) }
        }
        var v = barValue() ?? 0
        var slope: Double? = (!content.isNull && content.height > pf.height + 1) ? -Double(content.height - pf.height) : nil
        print("diag: scroll bar: value \(String(format: "%.4f", v)), content \(rect(content))")
        if slope == nil { print("diag: scroll bar: the content is not taller than the pane; no first guess") }
        var step = 0
        while let s = slope, let y = top(), step < 6 {
            step += 1
            let next = min(1, max(0, v + (goal - Double(y)) / s))
            _ = AXUIElementSetAttributeValue(bar, kAXValueAttribute as CFString, NSNumber(value: next))
            Thread.sleep(forTimeInterval: 0.8)
            guard let y2 = top() else { break }
            print("diag: scroll bar \(String(format: "%.4f", v)) -> \(String(format: "%.4f", next)) (read back "
                  + "\(barValue().map { String(format: "%.4f", $0) } ?? "?")): text top \(Int(y)) -> \(Int(y2)), goal \(Int(goal))")
            if verify().ok { succeed("scroll bar to \(String(format: "%.3f", next)), step \(step)", "; \(why)") }
            if abs(next - v) < 1e-6 { print("diag: scroll bar: at its end"); break }
            if abs(Double(y2 - y)) < 0.5 { print("diag: scroll bar: the text did not move"); break }
            slope = Double(y2 - y) / (next - v)
            v = next
        }
    } else {
        print("the content pane has no vertical scroll bar")
    }
    // 3. Scroll-wheel events over the content pane. 28.0 (B8): the pointer goes to a point whose top element
    // is in the pane and is a text, a group or the pane itself (until B8 the middle of the pane, which can
    // be a 3D view that takes the wheel for zooming); every candidate is logged.
    var pointer: CGPoint?
    if let f = frame(t.e) {
        let xs = [f.minX - 8, f.minX + 4, visible.midX]
        let ys = [visible.midY, visible.minY + 24, visible.maxY - 24]
        search: for y in ys {
            for x in xs where visible.contains(CGPoint(x: x, y: y)) {
                let p = CGPoint(x: x, y: y)
                let h = hit(p)
                let role = h.map { info($0).role } ?? ""
                let ok = h.map { pid($0) == app.processIdentifier && isInside($0, pane.0) } ?? false
                    && ["AXStaticText", "AXGroup", "AXScrollArea"].contains(role)
                print("diag: wheel pointer candidate (\(Int(x)), \(Int(y))): \(describe(h))\(ok ? " - taken" : "")")
                if ok { pointer = p; break search }
            }
        }
    }
    let centre = pointer ?? CGPoint(x: visible.midX, y: visible.midY)
    if pointer == nil { print("diag: no candidate taken; the wheel events go to the middle of the visible pane") }
    CGWarpMouseCursorPosition(centre)
    var last: CGFloat = .nan
    var still = 0
    for _ in 0..<60 {
        guard let y = top() else { break }
        if verify().ok { succeed("scroll wheel at (\(Int(centre.x)), \(Int(centre.y)))", "; \(why)") }
        if y == last { still += 1; if still >= 3 { break } } else { still = 0 }
        last = y
        let delta = max(-400, min(400, -(Double(y) - goal)))
        if let e = CGEvent(scrollWheelEvent2Source: nil, units: .pixel, wheelCount: 1,
                           wheel1: Int32(delta.rounded()), wheel2: 0, wheel3: 0) {
            e.location = centre
            e.post(tap: .cghidEventTap)
        }
        Thread.sleep(forTimeInterval: 0.25)
    }
    print("diag: after the scroll wheel: \(state())")
    // 28.0 (B8): no acceptance of a text that is only partly in view (until B8: "SCROLLED (as far as the
    // pane scrolls; partly in view …)", e.g. the |ψ|² headings half under the controls above the pane)
    die("NOT SCROLLED: \"\(target)\"\(how) is not fully in view: \(verify().text); \(why); \(paneText)", 4)

case "textarea":
    let maxChars = Int(args.first ?? "") ?? Int.max
    var value: String?
    walk(frontWindow(ax)) { i in
        if i.role == "AXTextArea" { value = i.value; return false }
        return true
    }
    guard let v = value else { die("NOT FOUND: no text area", 3) }
    print("OUTPUT FILE: \(v.count) characters")
    print(String(v.prefix(maxChars)))

default:
    usage()
}
