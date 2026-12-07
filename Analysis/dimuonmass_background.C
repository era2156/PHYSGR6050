
#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "Math/Vector4Dfwd.h"
#include "Math/Vector4D.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TF1.h"
#include "TLegend.h"
#include "TMath.h"
#include "TLine.h"

using namespace ROOT::VecOps;

float invariantmass(const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi, const RVec<float>& mass)
{
    // construct two muon candidate four vector objects using the four vector class PtEtaPhiMVector 
    ROOT::Math::PtEtaPhiMVector m1(pt[0], eta[0], phi[0], mass[0]);
    ROOT::Math::PtEtaPhiMVector m2(pt[1], eta[1], phi[1], mass[1]);

    // add four vectors and compute mass with relativistic kinematic operations of four vector class
    return(m1+m2).mass(); 
}


void dimuonmass_background()
{
    ROOT::EnableImplicitMT();

    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");

    auto df_2mu = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");

    auto df_mass = df_2mu.Define("Dimuon_mass", invariantmass,{"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});

    // opposite-sign muon pairs
    auto df_os = df_mass.Filter("Muon_charge[0] != Muon_charge[1]","Opposite-sign muon pairs");

    // same-sign muon pairs
    auto df_ls = df_mass.Filter("Muon_charge[0] == Muon_charge[1]","Same-sign muon pairs");

    const int bins = 30000;
    const double mass_low = 0.25;
    const double mass_high = 300.0;

    auto h_os = df_os.Histo1D({"h_os", "Dimuon Mass; m_{#mu#mu} [GeV]; Events",bins, mass_low, mass_high}, "Dimuon_mass");
    auto h_ls = df_ls.Histo1D({"h_ls", "Dimuon Mass; m_{#mu#mu} [GeV]; Events",bins, mass_low, mass_high}, "Dimuon_mass");

    // clone opposite-sign TObject histogram and convert to TH1D, perform same-sign subtraction
    auto h_sub = std::unique_ptr<TH1D>(static_cast<TH1D*>(h_os->Clone("h_sub")));
    h_sub->SetTitle("Background-subtracted Dimuon Mass; m_{#mu#mu} [GeV]; Events");
    h_sub->Add(h_ls.GetPtr(), -1.0);

    auto n_total = df.Count();
    auto n_2mu = df_2mu.Count();
    auto n_os = df_os.Count();
    auto n_ls = df_ls.Count();

    std::cout << "Total events: " << *n_total << std::endl;
    std::cout << "Number of events with exactly 2 muons: " << *n_2mu << std::endl;
    std::cout << "Number of events with opposite-sign dimuons: " << *n_os << std::endl;
    std::cout << "Number of events with like-sign dimuons: " << *n_ls << std::endl;
    std::cout << "Percentage of OS 2-muon events:  " << 100.0 * double(*n_os) / double(*n_2mu) << "%\n";
    std::cout << "Percentage of LS 2-muon events:  " << 100.0 * double(*n_ls) / double(*n_2mu) << "%\n";

    gStyle->SetOptStat(0);
    h_os->SetLineColor(kRed);
    //h_os->SetLineWidth(2);
    h_ls->SetLineColor(kBlue);
    //h_ls->SetLineWidth(2);
    h_sub->SetLineColor(kBlack);
    h_sub->SetLineWidth(2);

    // ==========================================
    // opposite-sign vs same-sign overlay
    // ==========================================

    TCanvas* c = new TCanvas("c_charge", "Opposite-sign vs Same-sign Dimuon Mass",1200, 800);
    c->SetLogx();
    c->SetLogy();
    h_os->SetTitle("Opposite-sign vs Same-sign Dimuon Mass; m_{#mu#mu} [GeV]; Events");
    h_os->Draw("HIST");
    h_ls->Draw("HIST SAME");
    TLegend* legend = new TLegend(0.65, 0.75, 0.88, 0.88);
    legend->AddEntry(h_os.GetPtr(),"Opposite-sign ( #mu^{+}#mu^{-}) ", "l");
    legend->AddEntry(h_ls.GetPtr(),"Same-sign ( #mu^{+}#mu^{+}, #mu^{-}#mu^{-} )", "l");
    legend->Draw();
    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.035);
    label.DrawLatex(0.12, 0.92, "CMS Open Data");
    c->SaveAs("dimuonBackgroundComparison.pdf");

    // ==========================================
    // background-subtracted spectrum
    // ==========================================

    TCanvas* c_sub = new TCanvas("c_sub", "Background-subtracted Dimuon Mass", 1400, 900);
    c_sub->SetLogx();
    h_sub->SetTitle("Background-subtracted Dimuon Mass; m_{#mu#mu} [GeV]; Events");

    // leave room above peaks for labels
    double ymax = h_sub->GetMaximum();
    double ymin = h_sub->GetMinimum();
    h_sub->SetMaximum(ymax * 1.35);
    h_sub->SetMinimum(ymin < 0 ? ymin * 1.2 : 0);
    h_sub->Draw("HIST");

    // resonance lines and labels 

    const double masses[] =
    {
        0.547,    // eta
        0.775,   // rho
        0.783,   // omega
        1.019,   // phi
        3.097,   // J/psi
        9.460,   // Upsilon 1S
        10.023,  // Upsilon 2S
        10.355,  // Upsilon 3S
        91.188   // Z
    };

    const char* names[] =
    {
        "#eta",
        "#rho",
        "#omega",
        "#phi",
        "J/#psi",
        "#Upsilon(1S)",
        "#Upsilon(2S)",
        "#Upsilon(3S)",
        "Z"
    };

    // adjust label positions
    // coords are fractions of the hist max

    const double label_y[] =
    {
        0.88,  // rho
        0.88,  // rho
        0.96,  // omega
        0.88,  // phi
        1.12,  // J/psi
        0.88,  // Upsilon 1S
        1.02,  // Upsilon 2S
        1.14,  // Upsilon 3S
        0.88   // Z
    };

    // horizontal offsets to prevent overlapping 
    const double label_x[] =
    {
        0.550,   // eta
        0.770,  // rho
        0.795,  // omega
        1.019,  // phi
        3.097,  // J/psi
        9.460,  // Upsilon 1S
        10.023, // Upsilon 2S
        10.355, // Upsilon 3S
        91.188  // Z
    };

    // vertical reference lines for PDG masses and peak labels
    TLine* resonance_lines[9];
    TLatex* resonance_labels[9];

    for (int i = 0; i < 9; i++) 
    {
        resonance_lines[i] = new TLine(masses[i], 0, masses[i], ymax * 0.82);
        resonance_lines[i]->SetLineColor(kGray + 2);
        resonance_lines[i]->SetLineStyle(2);
        resonance_lines[i]->SetLineWidth(1);
        resonance_lines[i]->Draw("SAME");

        resonance_labels[i] = new TLatex(label_x[i],ymax * label_y[i],names[i]);
        resonance_labels[i]->SetTextAlign(21);
        resonance_labels[i]->SetTextSize(0.025);
        resonance_labels[i]->SetTextColor(kBlack);
        resonance_labels[i]->Draw("SAME");
    }

    TLatex label_sub;
    label_sub.SetNDC();
    label_sub.SetTextSize(0.035);
    label_sub.DrawLatex(0.12, 0.92, "CMS Open Data");
    TLegend* legend_sub = new TLegend(0.65, 0.80, 0.88, 0.88);
    legend_sub->AddEntry(h_sub.get(),"Opposite-sign - Same-sign","l");
    legend_sub->Draw();
    c_sub->SaveAs("dimuonBackgroundSubtracted.pdf");
}


int main()
{
    dimuonmass_background();
}
