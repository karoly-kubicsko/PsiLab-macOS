//
//  HydrogenScene.swift
//  PsiLab
//
//  ΨLab 25.0: the 3D pictures of the hydrogen eigenfunctions (SceneKit, z up):
//  - the surface |ψ_nlm|² = c (the backend's marching tetrahedra on a cube grid), coloured by the
//    sign of a real function (blue +, red −) or by the phase of a complex one (a hue for arg ψ =
//    mφ, + π where R P_l^|m| < 0), as the RegionPlot3D pictures of the Mathematica notebook;
//  - the directional diagram of the angular part: in every direction (ϑ, φ) a vector of length
//    |Y(ϑ, φ)|, the tips joined into a surface, coloured by the sign (or the phase);
//  - small off-screen pictures of the surfaces for the gallery of a shell.
//

import SwiftUI
import SceneKit
import AppKit
import simd

/// A triangle mesh with a colour per vertex (RGBA).
nonisolated struct ColoredMesh: Sendable {
    var positions: [Float] = []
    var normals: [Float] = []
    var colors: [Float] = []
    var indices: [Int32] = []

    var vertexCount: Int { positions.count / 3 }
    var triangleCount: Int { indices.count / 3 }
}

nonisolated enum HydrogenColors {
    static let positive: (Float, Float, Float) = (0.18, 0.45, 0.95)
    static let negative: (Float, Float, Float) = (0.93, 0.30, 0.22)

    /// the colour of the phase (radians): a hue circle (0 red, 2π/3 green, 4π/3 blue)
    static func phase(_ angle: Double) -> (Float, Float, Float) {
        var h = angle / (2 * Double.pi)
        h -= floor(h)
        let s = 0.72, v = 0.95
        let i = Int(h * 6) % 6
        let f = h * 6 - floor(h * 6)
        let p = v * (1 - s), q = v * (1 - f * s), t = v * (1 - (1 - f) * s)
        let rgb: (Double, Double, Double)
        switch i {
        case 0: rgb = (v, t, p)
        case 1: rgb = (q, v, p)
        case 2: rgb = (p, v, t)
        case 3: rgb = (p, q, v)
        case 4: rgb = (t, p, v)
        default: rgb = (v, p, q)
        }
        return (Float(rgb.0), Float(rgb.1), Float(rgb.2))
    }

    /// the colour of a vertex at (x, y): by the sign (real functions) or by the phase mφ (+ π for
    /// the negative part) of a complex function
    static func color(x: Float, y: Float, negative: Bool, orbital o: HydrogenOrbital) -> (Float, Float, Float) {
        if o.real { return negative ? HydrogenColors.negative : HydrogenColors.positive }
        let phi = atan2(Double(y), Double(x))
        return phase(Double(o.m) * phi + (negative ? Double.pi : 0))
    }
}

nonisolated enum HydrogenMeshes {
    /// The two parts of the |ψ|² surface with their colours.
    static func surface(_ s: HydrogenSurfaces, orbital o: HydrogenOrbital) -> [ColoredMesh] {
        [(s.positive, false), (s.negative, true)].compactMap { pair -> ColoredMesh? in
            let (mesh, negative) = pair
            guard mesh.triangleCount > 0 else { return nil }
            var out = ColoredMesh(positions: mesh.positions, normals: mesh.normals, colors: [], indices: mesh.indices)
            out.colors.reserveCapacity(mesh.vertexCount * 4)
            for v in 0..<mesh.vertexCount {
                let c = HydrogenColors.color(x: mesh.positions[3 * v], y: mesh.positions[3 * v + 1], negative: negative, orbital: o)
                out.colors += [c.0, c.1, c.2, 1]
            }
            return out
        }
    }

    /// The directional diagram r = |Y(ϑ, φ)| of the angular part (nt × np directions).
    static func directional(_ o: HydrogenOrbital, nt: Int = 90, np: Int = 180) throws -> (mesh: ColoredMesh, radius: Double) {
        var theta: [Double] = [], phi: [Double] = []
        theta.reserveCapacity((nt + 1) * (np + 1))
        for i in 0...nt {
            for j in 0...np {
                theta.append(Double(i) * Double.pi / Double(nt))
                phi.append(Double(j) * 2 * Double.pi / Double(np))
            }
        }
        let y = try PsiLabEngine.hydrogenAngular(l: o.l, m: o.m, real: o.real, theta: theta, phi: phi)
        var mesh = ColoredMesh()
        var radius = 0.0
        for k in theta.indices {
            let r = abs(y[k])
            radius = max(radius, r)
            let st = sin(theta[k])
            let x = r * st * cos(phi[k]), yy = r * st * sin(phi[k]), z = r * cos(theta[k])
            mesh.positions += [Float(x), Float(yy), Float(z)]
            let c: (Float, Float, Float)
            if o.real {
                c = y[k] < 0 ? HydrogenColors.negative : HydrogenColors.positive
            } else {
                c = HydrogenColors.phase(Double(o.m) * phi[k] + (y[k] < 0 ? Double.pi : 0))
            }
            mesh.colors += [c.0, c.1, c.2, 1]
        }
        let row = np + 1
        for i in 0..<nt {
            for j in 0..<np {
                let a = Int32(i * row + j), b = Int32(i * row + j + 1)
                let c = Int32((i + 1) * row + j), d = Int32((i + 1) * row + j + 1)
                mesh.indices += [a, c, b, b, c, d]
            }
        }
        mesh.normals = vertexNormals(mesh.positions, mesh.indices)
        return (mesh, radius)
    }

    /// The radius beyond which |Ψ_nl·|² < density in every direction (|Y|² ≤ (2l+1)/(4π)), from
    /// R_nl on a radial grid: the frame of the |Ψ|² viewer (26.0).
    /// 27.0: Z the nuclear charge (the radii shrink as 1/Z).
    static func reach(n: Int, l: Int, density: Double, Z: Int = 1) -> Double {
        let rmax = (2.0 * Double(n * n) + 40.0 * Double(n)) / Double(max(1, Z))
        let count = 8000
        let r = (1...count).map { Double($0) * rmax / Double(count) }
        guard let R = try? PsiLabEngine.hydrogenRadial(n: n, l: l, r: r, Z: Z) else { return rmax }
        let bound = Double(2 * l + 1) / (4 * Double.pi)
        var last = 0.0
        for k in r.indices where R[k] * R[k] * bound >= density { last = r[k] }
        return max(last, 0.5 / Double(max(1, Z)))
    }

    /// Normals as the sums of the (area-weighted) normals of the triangles around a vertex.
    static func vertexNormals(_ p: [Float], _ idx: [Int32]) -> [Float] {
        var n = [Float](repeating: 0, count: p.count)
        var t = 0
        while t + 2 < idx.count {
            let a = Int(idx[t]) * 3, b = Int(idx[t + 1]) * 3, c = Int(idx[t + 2]) * 3
            let u = SIMD3<Float>(p[b] - p[a], p[b + 1] - p[a + 1], p[b + 2] - p[a + 2])
            let v = SIMD3<Float>(p[c] - p[a], p[c + 1] - p[a + 1], p[c + 2] - p[a + 2])
            let f = simd_cross(u, v)
            for k in [a, b, c] {
                n[k] += f.x
                n[k + 1] += f.y
                n[k + 2] += f.z
            }
            t += 3
        }
        var k = 0
        while k + 2 < n.count {
            let len = (n[k] * n[k] + n[k + 1] * n[k + 1] + n[k + 2] * n[k + 2]).squareRoot()
            if len > 0 {
                n[k] /= len
                n[k + 1] /= len
                n[k + 2] /= len
            } else {
                n[k + 2] = 1
            }
            k += 3
        }
        return n
    }
}

/// Builds the scenes (main actor: SceneKit nodes).
enum HydrogenSceneBuilder {
    static func geometry(_ mesh: ColoredMesh) -> SCNGeometry {
        let stride3 = MemoryLayout<Float>.size * 3
        let positions = mesh.positions.withUnsafeBufferPointer { Data(buffer: $0) }
        let normals = mesh.normals.withUnsafeBufferPointer { Data(buffer: $0) }
        let colors = mesh.colors.withUnsafeBufferPointer { Data(buffer: $0) }
        let indices = mesh.indices.withUnsafeBufferPointer { Data(buffer: $0) }
        let vertexSource = SCNGeometrySource(data: positions, semantic: .vertex, vectorCount: mesh.vertexCount,
                                             usesFloatComponents: true, componentsPerVector: 3,
                                             bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0, dataStride: stride3)
        let normalSource = SCNGeometrySource(data: normals, semantic: .normal, vectorCount: mesh.vertexCount,
                                             usesFloatComponents: true, componentsPerVector: 3,
                                             bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0, dataStride: stride3)
        let colorSource = SCNGeometrySource(data: colors, semantic: .color, vectorCount: mesh.vertexCount,
                                            usesFloatComponents: true, componentsPerVector: 4,
                                            bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0,
                                            dataStride: MemoryLayout<Float>.size * 4)
        let element = SCNGeometryElement(data: indices, primitiveType: .triangles, primitiveCount: mesh.triangleCount,
                                         bytesPerIndex: MemoryLayout<Int32>.size)
        let g = SCNGeometry(sources: [vertexSource, normalSource, colorSource], elements: [element])
        let material = SCNMaterial()
        material.diffuse.contents = NSColor.white
        material.specular.contents = NSColor(white: 1, alpha: 0.3)
        material.shininess = 0.35
        material.lightingModel = .blinn
        material.isDoubleSided = true
        g.materials = [material]
        return g
    }

    /// A scene with the meshes, the axes x, y, z (half length `extent`, bohr or the unit of the
    /// diagram), a dot at the nucleus and a camera looking from (1, −1.3, 0.6) with z up.
    /// 27.0: `nuclei`, the positions of the nuclei (bohr; H₂⁺: two on the z axis).
    static func scene(_ meshes: [ColoredMesh], extent: Double, axes: Bool = true, background: NSColor? = nil,
                      nuclei: [SIMD3<Float>] = [SIMD3<Float>(0, 0, 0)])
        -> (scene: SCNScene, camera: SCNNode) {
        let scene = SCNScene()
        scene.background.contents = background ?? NSColor.textBackgroundColor
        let e = Float(max(extent, 1e-6))
        for mesh in meshes where mesh.triangleCount > 0 {
            let node = SCNNode(geometry: geometry(mesh))
            node.name = "surface"
            scene.rootNode.addChildNode(node)
        }
        let nucleus = SCNSphere(radius: CGFloat(e * 0.018))
        let nm = SCNMaterial()
        nm.diffuse.contents = NSColor.labelColor
        nucleus.materials = [nm]
        for position in nuclei {
            let node = SCNNode(geometry: nucleus)
            node.simdPosition = position
            scene.rootNode.addChildNode(node)
        }
        if axes {
            let length = e * 1.25
            for (name, dir) in [("x", SIMD3<Float>(1, 0, 0)), ("y", SIMD3<Float>(0, 1, 0)), ("z", SIMD3<Float>(0, 0, 1))] {
                let cyl = SCNCylinder(radius: CGFloat(e * 0.005), height: CGFloat(2 * length))
                let m = SCNMaterial()
                m.diffuse.contents = NSColor.secondaryLabelColor
                m.lightingModel = .constant
                cyl.materials = [m]
                let axis = SCNNode(geometry: cyl)
                // SCNCylinder is along y
                if name == "x" { axis.eulerAngles = SCNVector3(0, 0, -CGFloat.pi / 2) }
                if name == "z" { axis.eulerAngles = SCNVector3(CGFloat.pi / 2, 0, 0) }
                scene.rootNode.addChildNode(axis)
                let text = SCNText(string: name, extrusionDepth: 0)
                text.font = NSFont.systemFont(ofSize: 1, weight: .medium)
                text.flatness = 0.05
                let tm = SCNMaterial()
                tm.diffuse.contents = NSColor.labelColor
                tm.lightingModel = .constant
                text.materials = [tm]
                let label = SCNNode(geometry: text)
                let s = e * 0.12
                label.scale = SCNVector3(CGFloat(s), CGFloat(s), CGFloat(s))
                let tip = dir * (length + e * 0.05)
                label.position = SCNVector3(CGFloat(tip.x), CGFloat(tip.y), CGFloat(tip.z))
                label.constraints = [SCNBillboardConstraint()]
                scene.rootNode.addChildNode(label)
            }
        }
        let ambient = SCNNode()
        ambient.light = SCNLight()
        ambient.light?.type = .ambient
        ambient.light?.intensity = 380
        scene.rootNode.addChildNode(ambient)

        let camera = SCNNode()
        camera.camera = SCNCamera()
        placeCamera(camera, extent: extent)
        scene.rootNode.addChildNode(camera)
        return (scene, camera)
    }

    /// The starting view: from (1, −1.3, 0.6), z up, the cube of half width `extent` in the frame.
    static func placeCamera(_ camera: SCNNode, extent: Double) {
        let e = Float(max(extent, 1e-6))
        camera.camera?.fieldOfView = 32
        camera.camera?.zNear = Double(e) * 0.01
        camera.camera?.zFar = Double(e) * 40
        let back = simd_normalize(SIMD3<Float>(1, -1.3, 0.6))
        let distance = e * 1.45 / Float(tan(16.0 * Double.pi / 180))
        let eye = back * distance
        camera.position = SCNVector3(CGFloat(eye.x), CGFloat(eye.y), CGFloat(eye.z))
        camera.simdOrientation = Molecule3DController.cameraOrientation(up: SIMD3<Float>(0, 0, 1), toward: back)
    }

    /// 26.0: replaces the surfaces of a scene (a new density: the camera and the axes stay).
    static func setSurfaces(_ meshes: [ColoredMesh], in scene: SCNScene) {
        scene.rootNode.childNodes.filter { $0.name == "surface" }.forEach { $0.removeFromParentNode() }
        for mesh in meshes where mesh.triangleCount > 0 {
            let node = SCNNode(geometry: geometry(mesh))
            node.name = "surface"
            scene.rootNode.addChildNode(node)
        }
    }

    /// A picture of a scene (off screen), for the gallery.
    static func snapshot(_ scene: SCNScene, camera: SCNNode, size: CGSize, renderer: SCNRenderer) -> NSImage {
        renderer.scene = scene
        renderer.pointOfView = camera
        renderer.autoenablesDefaultLighting = true
        return renderer.snapshot(atTime: 0, with: size, antialiasingMode: .multisampling4X)
    }
}

/// 26.0: one SCNView for the life of a viewer. SwiftUI's SceneView was given a new identity for
/// every new surface (a new density, a reset), so each change made a new SCNView with its own Metal
/// renderer; with the 64 and more viewers of the gallery of shell n ≥ 8 the app ran out of them and
/// crashed. Here the scene and the point of view are replaced in the one view (`token` changes).
struct HydrogenSCNView: NSViewRepresentable {
    var scene: SCNScene
    var camera: SCNNode
    var token: String

    final class Coordinator {
        var token = ""
    }

    func makeCoordinator() -> Coordinator { Coordinator() }

    func makeNSView(context: Context) -> SCNView {
        let view = SCNView(frame: .zero, options: nil)
        view.allowsCameraControl = true
        view.autoenablesDefaultLighting = true
        view.antialiasingMode = .multisampling4X
        view.backgroundColor = .textBackgroundColor
        view.scene = scene
        view.pointOfView = camera
        context.coordinator.token = token
        return view
    }

    func updateNSView(_ view: SCNView, context: Context) {
        guard context.coordinator.token != token else { return }
        if view.scene !== scene { view.scene = scene }
        view.pointOfView = camera
        context.coordinator.token = token
    }

    static func dismantleNSView(_ view: SCNView, coordinator: Coordinator) {
        view.scene = nil
    }
}

/// A 3D viewer of a hydrogen scene, as the orbital viewer of the Orbitals page: drag to rotate,
/// scroll or pinch to zoom, Option-drag to move; the button in the corner returns to the starting
/// view (z up). The frame of the view is `extent` (half width of the cube shown); a new `serial`
/// with the same extent replaces only the surfaces (the view keeps its rotation), a new extent
/// builds the scene again.
struct HydrogenSceneView: View {
    var meshes: [ColoredMesh]
    var extent: Double
    var serial: Int
    /// a smaller reset button (the gallery)
    var compact = false
    /// 27.0: the nuclei (bohr): one at the origin (atoms), two on the z axis (H₂⁺)
    var nuclei: [SIMD3<Float>] = [SIMD3<Float>(0, 0, 0)]

    @State private var scene = SCNScene()
    @State private var camera = SCNNode()
    @State private var builtExtent = -1.0
    @State private var builtSerial = -1
    @State private var generation = 0

    var body: some View {
        ZStack(alignment: .topTrailing) {
            HydrogenSCNView(scene: scene, camera: camera, token: "\(generation)")
            Button {
                HydrogenSceneBuilder.placeCamera(camera, extent: extent)
                generation += 1
            } label: {
                Image(systemName: "arrow.counterclockwise")
                    .font(compact ? .caption2 : .callout)
            }
            .buttonStyle(.borderless)
            .padding(compact ? 4 : 8)
            .help("Reset the view (z up)")
            .accessibilityLabel("Reset 3D view")
        }
        .onAppear { update() }
        .onChange(of: serial) { update() }
        .onChange(of: extent) { update() }
        .onChange(of: nuclei) { builtExtent = -1; update() }
    }

    private func update() {
        if extent != builtExtent {
            let built = HydrogenSceneBuilder.scene(meshes, extent: extent, nuclei: nuclei)
            scene = built.scene
            camera = built.camera
            builtExtent = extent
            generation += 1
        } else if serial != builtSerial {
            HydrogenSceneBuilder.setSurfaces(meshes, in: scene)
        }
        builtSerial = serial
    }
}

/// The hue circle of the phase of the complex functions.
struct PhaseLegend: View {
    var body: some View {
        HStack(spacing: 8) {
            Circle()
                .fill(AngularGradient(gradient: Gradient(colors: stride(from: 0.0, through: 1.0, by: 1.0 / 12).map { t in
                    let c = HydrogenColors.phase(-t * 2 * Double.pi)
                    return Color(red: Double(c.0), green: Double(c.1), blue: Double(c.2))
                }), center: .center))
                .frame(width: 22, height: 22)
            Text("phase arg ψ = mφ (+ π): red 0, green 2π/3, blue 4π/3")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
    }
}

/// The sign legend of the real functions.
struct SignLegend: View {
    var body: some View {
        HStack(spacing: 10) {
            swatch(HydrogenColors.positive)
            Text("ψ > 0").font(.caption)
            swatch(HydrogenColors.negative)
            Text("ψ < 0").font(.caption)
        }
        .foregroundStyle(.secondary)
    }

    private func swatch(_ c: (Float, Float, Float)) -> some View {
        RoundedRectangle(cornerRadius: 3)
            .fill(Color(red: Double(c.0), green: Double(c.1), blue: Double(c.2)))
            .frame(width: 14, height: 14)
    }
}
