//
//  MethodsView.swift
//  MacQC
//
//  Methods tab: the detailed results of Hartree–Fock, coupled cluster and Full CI, one page each
//  (the tabs of versions 3.0 and 4.0, combined so that the window keeps six tabs), and (7.0) the
//  molecular orbitals; (25.0) first the Analytic page: the hydrogen atom solved exactly.
//

import SwiftUI

struct MethodsView: View {
    @Bindable var model: AppModel

    var body: some View {
        VStack(spacing: 0) {
            Picker("Method", selection: $model.methodsPage) {
                ForEach(MethodsPage.allCases) { page in
                    Text(page.rawValue).tag(page)
                }
            }
            .pickerStyle(.segmented)
            .labelsHidden()
            .frame(maxWidth: 620)
            .padding(.top, 10)
            .padding(.bottom, 4)
            .accessibilityLabel("Method page")

            // 25.0: the page fills the rest of the tab, so that the switch above stays at the top
            // (a page without a result, a ContentUnavailableView, centred the whole stack)
            Group {
                switch model.methodsPage {
                case .analytic:
                    HydrogenAnalyticView(model: model)
                case .hartreeFock:
                    HartreeFockView(model: model)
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
