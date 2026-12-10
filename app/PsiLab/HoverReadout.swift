//
//  HoverReadout.swift
//  PsiLab
//
//  ΨLab 24.0: the readout of the cell under the pointer (the eigenvector maps, the Hamiltonian
//  matrix) in an object of its own. In 23.0 the readout was a @State of the whole tab, so every
//  move of the pointer rebuilt the tab: the chart with every cell of the map, or the image of the
//  matrix (decoded and coloured again, up to a million pixels). Now only the line that shows the
//  readout depends on it.
//

import SwiftUI

@MainActor
@Observable
final class HoverReadout {
    private(set) var text = ""

    /// Sets the text; nothing happens when it is unchanged (no redraw while the pointer stays in a cell).
    func set(_ new: String) {
        if new != text { text = new }
    }
}

/// The line of a readout: the only view that redraws when the pointer moves.
struct HoverReadoutText: View {
    var readout: HoverReadout
    var placeholder = ""

    var body: some View {
        Text(readout.text.isEmpty ? placeholder : readout.text)
    }
}
