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
//   axtool text [--press NAME] [--delay S]
//                                        the static texts of the window, one per line, in the order
//                                        of System Events' "entire contents" (depth first); with
//                                        --press, first press the control NAME (as tab.applescript)
//   axtool tree                          role | title | description of every element but static text
//   axtool layout                        the window frame and the frames of the tab buttons,
//                                        segmented controls, pop-up buttons and menu buttons
//   axtool press NAME [ROLE ...]         press the first control whose title or description is NAME
//                                        (a control with neither: whose label is NAME, see label(of:))
//   axtool press-after-popup NAME        press the first button after the pop-up button NAME
//   axtool popup NAME ITEM               choose the menu item ITEM of the pop-up button NAME
//                                        (press, press-after-popup and popup wait up to 10 s for NAME)
//   axtool scroll TEXT                   scroll the content pane until the static text TEXT is in view
//   axtool textarea [MAXCHARS]           the value of the first text area (the output file)
//
// Exit status: 0 done; 2 usage; 3 not found; 4 found but not scrolled into view; 5 time limit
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
    die("usage: axtool trusted | text [--press NAME] [--delay S] | tree | layout | press NAME [ROLE ...] | "
        + "press-after-popup NAME | popup NAME ITEM | scroll TEXT | textarea [MAXCHARS]", 2)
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
    var k = 0
    while k < args.count {
        if args[k] == "--press", k + 1 < args.count { pressName = args[k + 1]; k += 2 }
        else if args[k] == "--delay", k + 1 < args.count { delay = Double(args[k + 1]) ?? 2; k += 2 }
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
    walk(frontWindow(ax)) { i in
        if i.role == "AXStaticText" { out += i.value + "\n" }
        return true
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

case "scroll":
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
    func top() -> CGFloat? { frame(t.e)?.minY }
    func inView() -> Bool {
        guard let y = top() else { return false }
        return y >= pf.minY - 2 && y <= pf.maxY - 24
    }
    if inView() { print("IN VIEW already: \"\(target)\"\(how); \(paneText)"); exit(0) }
    // 1. AXScrollToVisible on the text itself (27.0 swallowed its error with `try`)
    let err = AXUIElementPerformAction(t.e, "AXScrollToVisible" as CFString)
    Thread.sleep(forTimeInterval: 0.6)
    if err == .success && inView() { print("SCROLLED (AXScrollToVisible) to \"\(target)\"\(how); \(paneText)"); exit(0) }
    let why = err == .success ? "AXScrollToVisible returned success but the text stayed out of view"
                              : "AXScrollToVisible failed with AXError \(err.rawValue)"
    print("AXScrollToVisible: \(why)")
    // 2. The vertical scroll bar of the content pane, set to the text's offset in the content
    if let bar = element(of: attribute(pane.0, kAXVerticalScrollBarAttribute as String)) {
        var content = CGRect.null
        for c in info(pane.0).children where info(c).role != "AXScrollBar" {
            if let f = frame(c) { content = content.union(f) }
        }
        if let y = top(), !content.isNull, content.height > pf.height + 1 {
            let fraction = min(1, max(0, (y - content.minY - 16) / (content.height - pf.height)))
            _ = AXUIElementSetAttributeValue(bar, kAXValueAttribute as CFString, NSNumber(value: Double(fraction)))
            Thread.sleep(forTimeInterval: 0.8)
            if inView() {
                print("SCROLLED (scroll bar to \(String(format: "%.3f", Double(fraction)))) to \"\(target)\"\(how); \(why); \(paneText)")
                exit(0)
            }
            print("scroll bar set to \(String(format: "%.3f", Double(fraction))): the text is still out of view")
        }
    } else {
        print("the content pane has no vertical scroll bar")
    }
    // 3. Scroll-wheel events over the content pane, until the text's top is near the pane's top
    let centre = CGPoint(x: pf.midX, y: pf.midY)
    CGWarpMouseCursorPosition(centre)
    var last: CGFloat = .nan
    var still = 0
    for _ in 0..<60 {
        guard let y = top() else { break }
        if inView() {
            print("SCROLLED (scroll wheel) to \"\(target)\"\(how); \(why); \(paneText)")
            exit(0)
        }
        if y == last { still += 1; if still >= 3 { break } } else { still = 0 }
        last = y
        let delta = max(-400, min(400, -(y - pf.minY - 24)))
        if let e = CGEvent(scrollWheelEvent2Source: nil, units: .pixel, wheelCount: 1,
                           wheel1: Int32(delta.rounded()), wheel2: 0, wheel3: 0) {
            e.location = centre
            e.post(tap: .cghidEventTap)
        }
        Thread.sleep(forTimeInterval: 0.25)
    }
    // The pane cannot scroll further and the text is partly in view: a heading at the top of the
    // content, partly under the control bar above the pane (Methods ▸ Analytic, |ψ|²).
    if let f = frame(t.e), f.minY < pf.minY, f.maxY > pf.minY + 2 {
        print("SCROLLED (as far as the pane scrolls; partly in view, its top \(Int(pf.minY - f.minY)) px above the pane) "
              + "to \"\(target)\"\(how); \(why); \(paneText)")
        exit(0)
    }
    die("NOT SCROLLED: \"\(target)\"\(how) at y \(top().map { String(Int($0)) } ?? "?"), \(why); \(paneText)", 4)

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
