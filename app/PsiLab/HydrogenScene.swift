//
//  HydrogenScene.swift
//  PsiLab
//
//  ΨLab 25.0: the 3D pictures of the hydrogen eigenfunctions (SceneKit, z up):
//  - the surface |ψ_nlm|² = c (the backend's marching tetrahedra on a cube grid), coloured by the
//    sign of a real function (blue +, red −: the material of the orbital viewer) or, for a complex one,
//    by the height z as in the RegionPlot3D pictures of the Mathematica notebook (29.0; until 28.0 by
//    the phase arg ψ = mφ, which the H₂⁺ page and the directional diagram keep);
//  - the directional diagram of the angular part: in every direction (ϑ, φ) a vector of length
//    |Y(ϑ, φ)|, the tips joined into a surface, coloured by the sign (or the phase);
//  - small off-screen pictures of the surfaces for the overview of a shell, 29.0: in the box, from the
//    viewpoint and in the light of the notebook.
//

import SwiftUI
import SceneKit
import AppKit
import simd

/// A triangle mesh with one colour, or with a colour per vertex (sRGB, RGBA).
nonisolated struct ColoredMesh: Sendable {
    /// 29.0: one colour for the whole mesh: the positive or the negative part of a real function
    enum Sign: Sendable { case positive, negative }

    var positions: [Float] = []
    var normals: [Float] = []
    var colors: [Float] = []
    var indices: [Int32] = []
    var sign: Sign?

    var vertexCount: Int { positions.count / 3 }
    var triangleCount: Int { indices.count / 3 }
}

nonisolated enum HydrogenColors {
    /// ψ > 0 blue, ψ < 0 red: LobeMaterial's colours as sRGB components (29.0; the legend, the polar
    /// diagram and the plane picture of H₂⁺ had the same numbers in another colour space)
    static let positive = components(LobeMaterial.positive)
    static let negative = components(LobeMaterial.negative)

    private static func components(_ color: NSColor) -> (Float, Float, Float) {
        guard let c = color.usingColorSpace(.sRGB) else { return (0.5, 0.5, 0.5) }
        return (Float(c.redComponent), Float(c.greenComponent), Float(c.blueComponent))
    }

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

    /// 29.0: Mathematica's Hue[h]: h = 0 red, 1/3 green, 2/3 blue, 1 red, fully saturated
    static func hue(_ h: Double) -> (Float, Float, Float) {
        let t = min(1, max(0, h)) * 6
        func channel(_ shift: Double) -> Float {
            let u = (t + shift).truncatingRemainder(dividingBy: 6)
            return Float(min(1, max(0, abs(u - 3) - 1)))
        }
        return (channel(0), channel(4), channel(2))
    }

    /// 29.0: the colour of the point at the height z of a surface between the heights lo and hi, the
    /// scaled z of the notebook's ColorFunction (Hue[z] with ColorFunctionScaling)
    static func height(_ z: Float, lo: Float, hi: Float) -> (Float, Float, Float) {
        hue(hi > lo ? Double((z - lo) / (hi - lo)) : 0)
    }

    /// 29.0: an sRGB component as the linear light SceneKit expects in the colours of the vertices. Until
    /// 28.0 the sRGB values were passed on, and every surface looked paler than its colour.
    static func linear(_ c: Float) -> Float {
        c <= 0.04045 ? c / 12.92 : Float(pow((Double(c) + 0.055) / 1.055, 2.4))
    }
}

/// How the two parts of a |ψ|² surface are coloured.
nonisolated enum SurfaceColoring: Sendable {
    case sign            // blue where ψ > 0, red where ψ < 0
    case height          // the notebook: a hue from the lowest to the highest point
    case phase(m: Int)   // a hue for arg ψ = mφ (+ π)
}

nonisolated enum HydrogenMeshes {
    /// The two parts of the |ψ|² surface with their colours.
    static func surface(_ s: HydrogenSurfaces, coloring: SurfaceColoring) -> [ColoredMesh] {
        // the heights of the whole surface (both parts)
        var lo = Float.infinity, hi = -Float.infinity
        for mesh in [s.positive, s.negative] {
            for v in 0..<mesh.vertexCount {
                lo = min(lo, mesh.positions[3 * v + 2])
                hi = max(hi, mesh.positions[3 * v + 2])
            }
        }
        return [(s.positive, false), (s.negative, true)].compactMap { pair -> ColoredMesh? in
            let (mesh, negative) = pair
            guard mesh.triangleCount > 0 else { return nil }
            var out = ColoredMesh(positions: mesh.positions, normals: mesh.normals, colors: [], indices: mesh.indices)
            if case .sign = coloring {
                out.sign = negative ? .negative : .positive
                return out
            }
            out.colors.reserveCapacity(mesh.vertexCount * 4)
            for v in 0..<mesh.vertexCount {
                let c: (Float, Float, Float)
                if case .phase(let m) = coloring {
                    let phi = atan2(Double(mesh.positions[3 * v + 1]), Double(mesh.positions[3 * v]))
                    c = HydrogenColors.phase(Double(m) * phi + (negative ? Double.pi : 0))
                } else {
                    c = HydrogenColors.height(mesh.positions[3 * v + 2], lo: lo, hi: hi)
                }
                out.colors += [c.0, c.1, c.2, 1]
            }
            return out
        }
    }

    /// 29.0: the largest coordinate of the meshes (the half width of the cube around the origin)
    static func reach(_ meshes: [ColoredMesh]) -> Double {
        Double(meshes.map { $0.positions.reduce(Float(0)) { max($0, abs($1)) } }.max() ?? 0)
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

/// 29.0: the material of every surface: the lobes of the molecular orbitals and the real functions of
/// the one-electron systems have the same blue and red.
enum LobeMaterial {
    nonisolated static var positive: NSColor { NSColor(calibratedRed: 0.18, green: 0.45, blue: 0.95, alpha: 1) }
    nonisolated static var negative: NSColor { NSColor(calibratedRed: 0.93, green: 0.30, blue: 0.22, alpha: 1) }
    /// the ambient light of the viewers (SceneKit adds the light at the camera)
    static let ambientIntensity: CGFloat = 350

    static func make(_ color: NSColor) -> SCNMaterial {
        let material = SCNMaterial()
        material.diffuse.contents = color
        material.specular.contents = NSColor(white: 1, alpha: 0.35)
        material.shininess = 0.4
        material.lightingModel = .blinn
        material.isDoubleSided = true
        return material
    }
}

/// Builds the scenes (main actor: SceneKit nodes).
enum HydrogenSceneBuilder {
    static func geometry(_ mesh: ColoredMesh) -> SCNGeometry {
        let stride3 = MemoryLayout<Float>.size * 3
        let positions = mesh.positions.withUnsafeBufferPointer { Data(buffer: $0) }
        let normals = mesh.normals.withUnsafeBufferPointer { Data(buffer: $0) }
        let indices = mesh.indices.withUnsafeBufferPointer { Data(buffer: $0) }
        let vertexSource = SCNGeometrySource(data: positions, semantic: .vertex, vectorCount: mesh.vertexCount,
                                             usesFloatComponents: true, componentsPerVector: 3,
                                             bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0, dataStride: stride3)
        let normalSource = SCNGeometrySource(data: normals, semantic: .normal, vectorCount: mesh.vertexCount,
                                             usesFloatComponents: true, componentsPerVector: 3,
                                             bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0, dataStride: stride3)
        let element = SCNGeometryElement(data: indices, primitiveType: .triangles, primitiveCount: mesh.triangleCount,
                                         bytesPerIndex: MemoryLayout<Int32>.size)
        if let sign = mesh.sign {
            let g = SCNGeometry(sources: [vertexSource, normalSource], elements: [element])
            g.materials = [LobeMaterial.make(sign == .positive ? LobeMaterial.positive : LobeMaterial.negative)]
            return g
        }
        var light = mesh.colors
        for k in light.indices where k % 4 != 3 { light[k] = HydrogenColors.linear(light[k]) }
        let colors = light.withUnsafeBufferPointer { Data(buffer: $0) }
        let colorSource = SCNGeometrySource(data: colors, semantic: .color, vectorCount: mesh.vertexCount,
                                            usesFloatComponents: true, componentsPerVector: 4,
                                            bytesPerComponent: MemoryLayout<Float>.size, dataOffset: 0,
                                            dataStride: MemoryLayout<Float>.size * 4)
        let g = SCNGeometry(sources: [vertexSource, normalSource, colorSource], elements: [element])
        g.materials = [LobeMaterial.make(.white)]
        return g
    }

    /// A scene with the meshes, the axes x, y, z (half length `extent`, bohr or the unit of the
    /// diagram), a dot at the nucleus and a camera looking from (1, −1.3, 0.6) with z up.
    /// 27.0: `nuclei`, the positions of the nuclei (bohr; H₂⁺: two on the z axis).
    /// 29.0: `dark`, the colours of the window's appearance (SceneKit took those of the system: a white
    /// viewer in a dark window).
    static func scene(_ meshes: [ColoredMesh], extent: Double, axes: Bool = true, dark: Bool = false,
                      nuclei: [SIMD3<Float>] = [SIMD3<Float>(0, 0, 0)])
        -> (scene: SCNScene, camera: SCNNode) {
        let scene = SCNScene()
        scene.background.contents = resolved(.textBackgroundColor, dark: dark)
        let e = Float(max(extent, 1e-6))
        for mesh in meshes where mesh.triangleCount > 0 {
            let node = SCNNode(geometry: geometry(mesh))
            node.name = "surface"
            scene.rootNode.addChildNode(node)
        }
        let nucleus = SCNSphere(radius: CGFloat(e * 0.018))
        let nm = SCNMaterial()
        nm.diffuse.contents = resolved(.labelColor, dark: dark)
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
                m.diffuse.contents = resolved(.secondaryLabelColor, dark: dark)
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
                tm.diffuse.contents = resolved(.labelColor, dark: dark)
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
        ambient.light?.intensity = LobeMaterial.ambientIntensity
        scene.rootNode.addChildNode(ambient)

        let camera = SCNNode()
        camera.camera = SCNCamera()
        placeCamera(camera, extent: extent)
        scene.rootNode.addChildNode(camera)
        return (scene, camera)
    }

    // MARK: 29.0: the box of the notebook (RegionPlot3D)

    /// The step of the tick marks of an axis −half … half: the smallest of 1, 2, 5, 10, 20, 50, … that is
    /// at least half of `half` (−10, 0, 10 for ±18 bohr), the next smaller one if its marks would lie on the
    /// corners of the box (20 for ±50 bohr).
    nonisolated static func tickStep(half: Double) -> Double {
        guard half > 0, half.isFinite else { return 1 }
        let decade = pow(10, floor(log10(half / 2)))
        let steps: [Double] = [0.5, 1, 2, 5, 10].map { $0 * decade }
        let k = steps.indices.dropFirst().first { steps[$0] >= half / 2 * (1 - 1e-9) } ?? 4
        return steps[k] > 0.97 * half ? steps[k - 1] : steps[k]
    }

    /// The scene of a picture of the shell overview: the surfaces in a wire box of ±`half` bohr with its
    /// tick marks, seen from Mathematica's default viewpoint (1.3, −2.4, 2). Surfaces coloured by height are
    /// lit from above, as in the notebook; the red and blue ones as in the orbital viewer.
    static func boxScene(_ meshes: [ColoredMesh], half: Double, dark: Bool) -> (scene: SCNScene, camera: SCNNode) {
        let scene = SCNScene()
        let h = Float(max(half, 1e-6))
        scene.background.contents = resolved(.textBackgroundColor, dark: dark)
        for mesh in meshes where mesh.triangleCount > 0 {
            let node = SCNNode(geometry: geometry(mesh))
            node.name = "surface"
            scene.rootNode.addChildNode(node)
        }
        let lines = SCNMaterial()
        lines.diffuse.contents = NSColor(white: dark ? 0.72 : 0.42, alpha: 1)
        lines.lightingModel = .constant
        func line(_ a: SIMD3<Float>, _ b: SIMD3<Float>) {
            let cylinder = SCNCylinder(radius: CGFloat(h * 0.0055), height: CGFloat(simd_distance(a, b)))
            cylinder.radialSegmentCount = 6
            cylinder.materials = [lines]
            let node = SCNNode(geometry: cylinder)
            node.simdPosition = (a + b) / 2
            node.simdOrientation = simd_quatf(from: SIMD3<Float>(0, 1, 0), to: simd_normalize(b - a))
            scene.rootNode.addChildNode(node)
        }
        for u in [-h, h] {
            for v in [-h, h] {
                line(SIMD3(-h, u, v), SIMD3(h, u, v))
                line(SIMD3(u, -h, v), SIMD3(u, h, v))
                line(SIMD3(u, v, -h), SIMD3(u, v, h))
            }
        }
        // the numbers: x at the front bottom edge, y at the top left edge, z at the front left edge
        let step = tickStep(half: half)
        let count = Int((half / step * (1 + 1e-9)).rounded(.down))
        for k in -count...count {
            let value = Double(k) * step, t = Float(value)
            let text = IonData.minus(String(format: "%g", value))
            line(SIMD3(t, -h, -h), SIMD3(t, -h * 0.96, -h))
            line(SIMD3(-h, t, h), SIMD3(-h * 0.96, t, h))
            line(SIMD3(-h, -h, t), SIMD3(-h * 0.96, -h, t))
            // the numbers next to the corners would run into those of the next axis
            guard abs(value) < 0.97 * half else { continue }
            scene.rootNode.addChildNode(label(text, at: SIMD3(t, -h * 1.12, -h * 1.12), size: h * 0.17, dark: dark))
            scene.rootNode.addChildNode(label(text, at: SIMD3(-h * 1.17, t, h * 1.04), size: h * 0.17, dark: dark))
            scene.rootNode.addChildNode(label(text, at: SIMD3(-h * 1.15, -h * 1.06, t), size: h * 0.17, dark: dark))
        }

        let ambient = SCNNode()
        ambient.light = SCNLight()
        ambient.light?.type = .ambient
        scene.rootNode.addChildNode(ambient)
        if meshes.contains(where: { $0.sign == nil }) {
            // no light at the camera once the scene has a light of its own
            ambient.light?.intensity = 260
            let sun = SCNNode()
            sun.light = SCNLight()
            sun.light?.type = .directional
            sun.light?.intensity = 900
            sun.simdOrientation = simd_quatf(from: SIMD3<Float>(0, 0, -1), to: simd_normalize(SIMD3<Float>(-0.25, 0.75, -1.3)))
            scene.rootNode.addChildNode(sun)
        } else {
            ambient.light?.intensity = LobeMaterial.ambientIntensity
        }

        let camera = SCNNode()
        camera.camera = SCNCamera()
        placeCamera(camera, box: half)
        scene.rootNode.addChildNode(camera)
        return (scene, camera)
    }

    /// Mathematica's ViewPoint {1.3, −2.4, 2} in units of the box, z up; the box and its numbers in the frame.
    static func placeCamera(_ camera: SCNNode, box half: Double) {
        let h = Float(max(half, 1e-6))
        camera.camera?.fieldOfView = 33
        camera.camera?.zNear = Double(h) * 0.5
        camera.camera?.zFar = Double(h) * 40
        let eye = SIMD3<Float>(1.3, -2.4, 2) * 2 * h
        let target = SIMD3<Float>(-0.06, 0, -0.12) * h
        camera.simdPosition = eye
        camera.simdOrientation = Molecule3DController.cameraOrientation(up: SIMD3<Float>(0, 0, 1),
                                                                        toward: simd_normalize(eye - target))
    }

    /// a number that always faces the camera, centred at `p`
    private static func label(_ string: String, at p: SIMD3<Float>, size: Float, dark: Bool) -> SCNNode {
        let text = SCNText(string: string, extrusionDepth: 0)
        text.font = NSFont.systemFont(ofSize: 10)
        text.flatness = 0.1
        let material = SCNMaterial()
        material.diffuse.contents = NSColor(white: dark ? 0.85 : 0.25, alpha: 1)
        material.lightingModel = .constant
        material.isDoubleSided = true
        text.materials = [material]
        let child = SCNNode(geometry: text)
        let (lo, hi) = text.boundingBox
        child.position = SCNVector3(-(lo.x + hi.x) / 2, -(lo.y + hi.y) / 2, 0)
        let node = SCNNode()
        node.addChildNode(child)
        let k = CGFloat(size / 10)
        node.scale = SCNVector3(k, k, k)
        node.simdPosition = p
        node.constraints = [SCNBillboardConstraint()]
        return node
    }

    /// A dynamic system colour as it looks in the light or the dark appearance (a picture made off screen
    /// does not follow the window).
    static func resolved(_ color: NSColor, dark: Bool) -> NSColor {
        var out = color
        NSAppearance(named: dark ? .darkAqua : .aqua)?.performAsCurrentDrawingAppearance {
            out = color.usingColorSpace(.sRGB) ?? color
        }
        return out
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
    /// 29.0: the notebook's box of ±`extent` with tick marks instead of the axes and the nuclei
    var box = false
    @Environment(\.colorScheme) private var colorScheme

    @State private var scene = SCNScene()
    @State private var camera = SCNNode()
    @State private var builtExtent = -1.0
    @State private var builtSerial = -1
    @State private var generation = 0

    var body: some View {
        ZStack(alignment: .topTrailing) {
            HydrogenSCNView(scene: scene, camera: camera, token: "\(generation)")
            Button {
                if box {
                    HydrogenSceneBuilder.placeCamera(camera, box: extent)
                } else {
                    HydrogenSceneBuilder.placeCamera(camera, extent: extent)
                }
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
        .onChange(of: colorScheme) { builtExtent = -1; update() }
    }

    private func update() {
        if extent != builtExtent {
            let built = box ? HydrogenSceneBuilder.boxScene(meshes, half: extent, dark: colorScheme == .dark)
                : HydrogenSceneBuilder.scene(meshes, extent: extent, dark: colorScheme == .dark, nuclei: nuclei)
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
            LaTeX.text("phase arg ψ = mφ (+ π): red 0, green 2π/3, blue 4π/3", size: 10)
                .foregroundStyle(.secondary)
        }
    }
}

/// 29.0: the colours of the complex functions: the height z on the surface, as in the notebook.
struct HeightLegend: View {
    var body: some View {
        HStack(spacing: 8) {
            Text("bottom").font(.caption)
            RoundedRectangle(cornerRadius: 3)
                .fill(LinearGradient(stops: (0...24).map { k in
                    let t = Double(k) / 24, c = HydrogenColors.hue(t)
                    return Gradient.Stop(color: Color(red: Double(c.0), green: Double(c.1), blue: Double(c.2)), location: t)
                }, startPoint: .leading, endPoint: .trailing))
                .frame(width: 120, height: 12)
            Text("top (height z)").font(.caption)
        }
        .foregroundStyle(.secondary)
        .accessibilityElement(children: .ignore)
        .accessibilityLabel("Colour: the height z of the point on the surface, from the bottom to the top")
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
