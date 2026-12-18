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

#include <algorithm>
#include <cmath>
#include <string>
#include <iostream>
#include "TFitResult.h"
#include "TFitResultPtr.h"

using namespace ROOT::VecOps;

// function to computer mother particle invariant mass
// args: vectors of muon candidate information
// passed by reference for computational efficiency 
// passed as constants to preserve original vectors
// output: float of reconstructed invariant mass 

float invariantmass(const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi, const RVec<float>& mass)
{
    // construct two muon candidate four vector objects using the four vector class PtEtaPhiMVector 
    ROOT::Math::PtEtaPhiMVector m1(pt[0], eta[0], phi[0], mass[0]);
    ROOT::Math::PtEtaPhiMVector m2(pt[1], eta[1], phi[1], mass[1]);

    // add four vectors and compute mass with relativistic kinematic operations of four vector class
    return(m1+m2).mass(); 
}

// relativistic Gaussian Breit-Wigner convolution 
// args: independent variable m, Breit-Wigner peak position M, Breit-Wigner intrinsic width, Gaussianresolution
double relBWGaussianConvolution(double m, double M, const double xmin, const double xmax, double Gamma, double sigma, const int N)
{
    // number of integration steps (must be even)
    // const int N = 1000;

    // integration step size
    const double h = (xmax - xmin) / N;

    double integral = 0.0;

    for (int i = 0; i <= N; i++)
    {
        double mp = xmin + i*h;

        // relativistic Breit-Wigner
        double numerator = M*M*Gamma*Gamma;
        double denominator = pow(mp*mp - M*M, 2) + pow(mp, 4)*Gamma*Gamma/(M*M);
        double BW = numerator / denominator;

        // gaussian 
        double G = exp(-pow(m-mp, 2)/(2*sigma*sigma))/ (sqrt(2.0*TMath::Pi())*sigma);

        // convolution integrand
        double integrand = BW * G;

        // Simpson's rule
        if (i == 0 || i == N)
        {
            integral += integrand;
        }
        else if (i % 2 == 0)
        {
            integral += 2.0*integrand;
        }
        else
        {
            integral += 4.0*integrand;
        }
    }

    integral *= h/3.0;
    return integral;
}


// Fixed-width convolution fit for one resonance
// TF1 parameters:
// [0] = normalization
// [1] = fitted resonance mass
// [2] = detector resolution sigma
// [3] = constant background
// [4] = linear background
// [5] = quadratic background
// Gamma is fixed to the PDG value.

TF1* fitFixedWidth(
    TH1D* hist,
    const char* fitName,
    const char* resonanceLabel,
    double pdgMass,
    double pdgWidth,
    double fitMin,
    double fitMax,
    double integrationMin,
    double integrationMax,
    double initialSigma,
    double maximumSigma,
    int N,
    TCanvas* canvas,
    TLatex& label,
    bool drawPlot = true
)
{
    // Expand integration limits to include the fit range and Gaussian tails.
    // The lower integration limit must remain physically nonnegative.

    // const double actualIntegrationMin = std::max(0.0, std::min(integrationMin, fitMin - 8.0*maximumSigma));
    // const double actualIntegrationMax = std::max(integrationMax, fitMax + 8.0*maximumSigma);

    const double actualIntegrationMin = integrationMin;
    const double actualIntegrationMax = integrationMax;

    // Construct convolution fit function

    TF1* fit = new TF1(
        fitName,

        [=](double* x, double* p)
        {
            double convolution = relBWGaussianConvolution(
                x[0],
                p[1],
                actualIntegrationMin,
                actualIntegrationMax,
                pdgWidth,
                p[2],
                N
            );

            return p[0] * convolution
                + p[3]
                + p[4] * x[0]
                + p[5] * x[0] * x[0];
        },

        fitMin,
        fitMax,
        6
    );

    // set parameters
    fit->SetParameters(hist->GetMaximum(),pdgMass,initialSigma,0.0,0.0,0.0);

    // constrain fitted mass around PDG mass
    double massRange = std::min(0.25*(fitMax-fitMin),std::max(3.0*initialSigma,0.002));

    fit->SetParLimits(0,0.0,1.0e12);
    fit->SetParLimits(1,pdgMass-massRange,pdgMass+massRange);
    fit->SetParLimits(2,std::max(1.0e-6,0.01*pdgWidth),maximumSigma);

    fit->SetLineColor(kRed);
    fit->SetLineWidth(2);
    fit->SetNpx(1000);

    // fit and retrieve convergence information
    //TFitResultPtr fitResult = hist->Fit(fit,"RS");
    TFitResultPtr fitResult = hist->Fit(fit,"RS0");

    int fitStatus = fitResult;
    int covarianceStatus = fitResult.Get() ? fitResult->CovMatrixStatus() : 0;

    // extract fitted quantities
    double fittedMass = fit->GetParameter(1);
    double fittedMassError = fit->GetParError(1);
    double resolution = fit->GetParameter(2);
    double resolutionError = fit->GetParError(2);
    double chi2 = fit->GetChisquare();
    int ndf = fit->GetNDF();
    double chi2ndf = (ndf > 0) ? chi2 / ndf : 0.0;

    // check whether fit converged
    if (fitStatus != 0 || covarianceStatus < 2)
    {
        std::cout << "\nWARNING: " << resonanceLabel << " fit may be unreliable.\n";
        std::cout << "Fit status: " << fitStatus << "\n";
        std::cout << "Covariance matrix status: " << covarianceStatus << "\n";
    }

    // check whether parameters reached their limits
    if (resolution <= 1.01*std::max(1.0e-6,0.01*pdgWidth) ||
        resolution >= 0.99*maximumSigma)
    {
        std::cout << "WARNING: detector resolution is close to a parameter limit.\n";
    }

    if (drawPlot)
    {
       

        canvas->Clear();
        canvas->SetLogx(0);
        canvas->SetLogy(0);

        hist->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
        hist->GetYaxis()->SetTitle("Events");
        hist->GetXaxis()->SetTitleSize(0.04);
        hist->GetYaxis()->SetTitleSize(0.04);

        hist->Draw("E");
        fit->Draw("SAME");

        TLegend* legend = new TLegend(0.53, 0.61, 0.89, 0.87);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.025);

        legend->AddEntry(hist, "CMS Data", "lep");
        legend->AddEntry(fit, "Fixed-width BW #otimes Gaussian", "l");

        legend->AddEntry((TObject*)nullptr,Form("M_{PDG} = %.5f GeV",pdgMass),"");
        legend->AddEntry((TObject*)nullptr,Form("#Gamma_{PDG} = %.6f GeV (fixed)",pdgWidth),"");
        legend->AddEntry((TObject*)nullptr,Form("M = %.5f #pm %.5f GeV",fittedMass,fittedMassError),"");
        legend->AddEntry((TObject*)nullptr,Form("#sigma_{det} = %.5f #pm %.5f GeV",resolution,resolutionError),"");
        legend->AddEntry((TObject*)nullptr,Form("#chi^{2}/ndf = %.2f/%d",chi2,ndf),"");
        legend->AddEntry((TObject*)nullptr,Form("#chi^{2}/ndf = %.2f",chi2ndf),"");

        legend->Draw();

        label.SetNDC(true);
        label.SetTextAlign(11);
        label.SetTextSize(0.025);
        label.DrawLatex(0.10,0.92,"#bf{CMS 2012 DoubleMuParked}");

        label.SetTextAlign(31);
        label.DrawLatex(0.90,0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

        canvas->Update();

        std::string filename = std::string("Fixed Width Fits/") + fitName + "_fixed_width.pdf";
        canvas->SaveAs(filename.c_str());

        // print results
        std::cout << "\n========================================\n";
        std::cout << resonanceLabel << " fixed-width fit\n";
        std::cout << "==================================x======\n";

        std::cout << "PDG mass:       " << pdgMass << " GeV\n";
        std::cout << "PDG width:      " << pdgWidth << " GeV (fixed)\n";

        std::cout << "Fitted mass:    "
                << fittedMass << " +/- "
                << fittedMassError << " GeV\n";

        std::cout << "Detector sigma: "
                << resolution << " +/- "
                << resolutionError << " GeV\n";

        std::cout << "Detector FWHM:  "
                << 2.355*resolution << " GeV\n";

        std::cout << "Chi2/NDF:       "
                << chi2 << "/" << ndf
                << " = " << chi2ndf << "\n";

        std::cout << "Fit status:     " << fitStatus << "\n";
        std::cout << "Covariance:     " << covarianceStatus << "\n";
    }

    return fit;
}



// ============================================================
// Main analysis
// ============================================================

void resolution_extraction()
{
    
    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");
    auto df_2mu = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");
    auto df_os = df_2mu.Filter("Muon_charge[0] != Muon_charge[1]","Events with two muons of opposite charge");
    auto df_mass = df_os.Define("Dimuon_mass", invariantmass, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});
    auto report = df_mass.Report();

    // histograms
    auto h_eta = df_mass.Histo1D({"eta", "#eta; m_{#mu#mu} (GeV); Events", 280, 0.48, 0.62},"Dimuon_mass");
    auto h_rho = df_mass.Histo1D({"rho", "#rho; m_{#mu#mu} (GeV); Events", 500, 0.50, 1.00},"Dimuon_mass");    
    auto h_omega = df_mass.Histo1D({"omega", "#rho,#omega; m_{#mu#mu} (GeV); Events", 240, 0.72, 0.84},"Dimuon_mass");
    auto h_phi = df_mass.Histo1D({"phi", "#phi; m_{#mu#mu} (GeV); Events", 480, 0.90, 1.14},"Dimuon_mass");
    auto h_jpsi = df_mass.Histo1D({"jpsi", "J/#psi; m_{#mu#mu} (GeV); Events", 400, 2.950, 3.250},"Dimuon_mass");
    auto h_psi2S = df_mass.Histo1D({"psi2S", "#psi'; m_{#mu#mu} (GeV); Events", 300, 3.58, 3.85},"Dimuon_mass");
    auto h_upsilon1S = df_mass.Histo1D({"upsilon1S", "Y(1S); m_{#mu#mu} (GeV); Events", 250, 9.20, 9.70},"Dimuon_mass");
    auto h_upsilon2S = df_mass.Histo1D({"upsilon2S", "Y(2S); m_{#mu#mu} (GeV); Events", 200, 9.85, 10.170},"Dimuon_mass");
    auto h_upsilon3S = df_mass.Histo1D({"upsilon3S", "Y(3S); m_{#mu#mu} (GeV); Events", 200, 10.20, 10.50},"Dimuon_mass");
    auto h_z = df_mass.Histo1D({"z", "Z; m_{#mu#mu} (GeV); Events", 1000, 80.0, 102.0},"Dimuon_mass");

    gStyle->SetOptStat(0);
    gStyle->SetTextFont(42);

    TCanvas* c = new TCanvas("c", "", 900, 750);
    TLatex label;


    // ========================================================
    // PDG parameters in GeV
    // ========================================================

    const double eta_mass = 0.547862;
    const double eta_width = 0.00000131;

    const double rho_mass = 0.77526;
    const double rho_width = 0.1474;

    const double omega_mass = 0.78266;
    const double omega_width = 0.00849;

    const double phi_mass = 1.019461;
    const double phi_width = 0.004249;

    const double jpsi_mass = 3.096900;
    const double jpsi_width = 0.0000926;

    const double psi2S_mass = 3.68610;
    const double psi2S_width = 0.000296;

    const double upsilon1S_mass = 9.46030;
    const double upsilon1S_width = 0.00005402;

    const double upsilon2S_mass = 10.0234;
    const double upsilon2S_width = 0.00003198;

    const double upsilon3S_mass = 10.3552;
    const double upsilon3S_width = 0.00002032;

    const double z_mass = 91.1876;
    const double z_width = 2.4952;


    // ========================================================
    // Fixed-width convolution fits
    // ========================================================

    TF1* fit_eta = fitFixedWidth(
        h_eta.GetPtr(),
        "eta",
        "#eta",
        eta_mass,
        eta_width,
        0.48, 0.62,
        0.40, 0.70,
        0.010,
        0.060,
        1000,
        c,
        label
    );

    TF1* fit_rho = fitFixedWidth(
        h_omega.GetPtr(),
        "rho",
        "#rho",
        rho_mass,
        rho_width,
        0.72, 0.84,
        0.65, 0.95,
        0.010,
        0.060,
        4000,
        c,
        label
   );

   TF1* fit_omega = fitFixedWidth(
        h_omega.GetPtr(),
        "omega",
        "#omega",
        omega_mass,
        omega_width,
        0.72, 0.84,
        0.65, 0.95,
        0.010,
        0.060,
        1000,
        c,
        label,
        false
    );

   fit_rho->SetLineColor(kRed);
   fit_rho->SetLineStyle(1);
   fit_omega->SetLineColor(kBlue + 1);
   fit_omega->SetLineStyle(1);
   fit_omega->Draw("SAME");
   TLegend* combinedLegend = new TLegend(0.14, 0.61, 0.59, 0.87);
   combinedLegend->SetBorderSize(0);
   combinedLegend->SetFillStyle(0);
   combinedLegend->SetTextSize(0.025);
   combinedLegend->AddEntry(h_rho.GetPtr(), "CMS Data", "lep");
   combinedLegend->AddEntry(fit_rho, "#rho: fixed PDG width", "l");
   combinedLegend->AddEntry(fit_omega, "#omega: fixed PDG width", "l");
   combinedLegend->Draw();
   c->Update();
   c->SaveAs("Fixed Width Fits/rho_omega_combined_fixed_width.pdf");


    TF1* fit_phi = fitFixedWidth(
        h_phi.GetPtr(),
        "phi",
        "#phi",
        phi_mass,
        phi_width,
        0.90, 1.14,
        0.75, 1.30,
        0.025,
        0.080,
        1000,
        c,
        label
    );

    TF1* fit_psi2S = fitFixedWidth(
        h_psi2S.GetPtr(),
        "psi'",
        "#psi'",
        psi2S_mass,
        psi2S_width,
        3.58, 3.85,
        3.57, 4.25,
        0.040,
        0.150,
        1000,
        c,
        label
    );

    TF1* fit_upsilon1S = fitFixedWidth(
        h_upsilon1S.GetPtr(),
        "upsilon1S",
        "#Upsilon(1S)",
        upsilon1S_mass,
        upsilon1S_width,
        9.20, 9.70,
        9.20, 9.7,
        0.080,
        0.250,
        1000,
        c,
        label
    );

    TF1* fit_upsilon2S = fitFixedWidth(
        h_upsilon2S.GetPtr(),
        "upsilon2S",
        "#Upsilon(2S)",
        upsilon2S_mass,
        upsilon2S_width,
        9.85, 10.170,
        9.8, 10.21,
        0.080,
        0.250,
        1000,
        c,
        label
    );

    TF1* fit_upsilon3S = fitFixedWidth(
        h_upsilon3S.GetPtr(),
        "upsilon3S",
        "#Upsilon(3S)",
        upsilon3S_mass,
        upsilon3S_width,
        10.20, 10.50,
        10.15, 10.65,
        0.080,
        0.250,
        1000,
        c,
        label
    );

    TF1* fit_z = fitFixedWidth(
        h_z.GetPtr(),
        "z",
        "Z",
        z_mass,
        z_width,
        80.0, 102.0,
        60.0, 120.0,
        1.5,
        5.0,
        1000,
        c,
        label
    );


    // TF1* fit_jpsi = fitFixedWidth(
    //     h_jpsi.GetPtr(),
    //     "jpsi",
    //     "J/#psi",
    //     jpsi_mass,
    //     jpsi_width,
    //     2.950, 3.250,
    //     2.9, 3.3,
    //     0.030,
    //     0.150,
    //     100000,
    //     c,
    //     label
    // );   
    TF1* fit_jpsi = fitFixedWidth(
        h_jpsi.GetPtr(),
        "jpsi",
        "J/#psi",
        jpsi_mass,
        jpsi_width,
        2.950, 3.250,
        2.9, 3.3,
        0.030,
        0.150,
        40000,
        c,
        label
    );

    report->Print();

    // compute efficiencies and print statistics 
    auto n_total = df.Count();
    auto n_2mu = df_2mu.Count();
    auto n_os = df_os.Count();

    std::cout << "Total events: " << *n_total << std::endl;
    std::cout << "Number of events with exactly 2 muons: " << *n_2mu << std::endl;
    std::cout << "Number of events with opposite-sign dimuons: " << *n_os << std::endl;

    double efficiency_2mu = double(*n_2mu) / double(*n_total);
    double efficiency_os = double(*n_os) / double(*n_2mu);
    double efficiency_total = double(*n_os) / double(*n_total);

    std::cout << "Efficiency of nMuon == 2: " << efficiency_2mu << std::endl;
    std::cout << "Efficiency of opposite-charge selection: " << efficiency_os << std::endl;
    std::cout << "Total selection efficiency: " << efficiency_total << std::endl;

}


int main()
{
    resolution_extraction();
}