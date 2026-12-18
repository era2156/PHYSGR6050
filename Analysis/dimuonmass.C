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
double relBWGaussianConvolution(double m, double M, const double xmin, const double xmax, double Gamma, double sigma, int N)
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



void dimuonmass()
{

    // implicit multithreading means ROOT manages the parallel processing automatically
    ROOT::EnableImplicitMT();

    // create dataframe, interface for analyzing data organized in columns, rows corresponding to events
    // useful as it records operations but executes later
    // and read in data
    // args: TTree containing event level information, root file containing data itself 
    // can refeer to individual branches by their name 

    // use remote root file location (lives on CERN's EOS storage system)
    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");
    
    // use local root file location 
    //ROOT::RDataFrame df("Events","Run2012BC_DoubleMuParked_Muons.root");

    // Filter() function selects events satisfying specific condition
    // args: filter condition on branch of TTree, descriptive label for filter operation in cut flow report
    // select events with nMuon == 2
    auto df_2mu = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");

    // select events with two oppositely charged muons
    auto df_os = df_2mu.Filter("Muon_charge[0] != Muon_charge[1]","Events with two muons of opposite charge");

    // Define() function creates new column 
    // args: new column reference, function that acts on all events, branches that are passed into the function (supplied in order!)
    // create new column for reconstructed invariant mass of filtered dimuon events
    auto df_mass = df_os.Define("Dimuon_mass", invariantmass, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});

    // request cut flow report for filters in analysis to summarize how many events pass each selection 
    auto report = df_mass.Report();

    // create histogram 
    // bin width should be chosen in relation to detector resolution and physical width of resonances
    // 10 MeV binning
    const auto bins = 30000;
    const auto low = 0.25;
    const auto up = 300.0;

    // Histo1D() function
    // args: histogram name, histogram title, number of bins, lower bound, upper bound, dataframe columns to plot
    auto hist = df_mass.Histo1D({"", "", bins, low, up},"Dimuon_mass");
    auto h_upsilon = df_mass.Histo1D({"Upsilon", "", 600, 8.0, 12.0},"Dimuon_mass");
    auto h_jpsi = df_mass.Histo1D({"Jpsi", "J/#psi; m_{#mu#mu} (GeV); Events", 600, 2.9, 3.3},"Dimuon_mass");
    auto h_z = df_mass.Histo1D({"z", "Z; m_{#mu#mu} (GeV); Events", 1000, 80.0, 102.0},"Dimuon_mass");
    auto h_rho = df_mass.Histo1D({"rho", "#rho; m_{#mu#mu} (GeV); Events", 500, 0.72, 0.84},"Dimuon_mass");
    auto h_omega = df_mass.Histo1D({"omega", "#rho,#omega; m_{#mu#mu} (GeV); Events", 500, 0.72, 0.84},"Dimuon_mass");

    // draw canvas, plot, add labels, save
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(42);
    auto c = new TCanvas("c", "", 800, 700);
    c->SetLogx();
    c->SetLogy();
    hist->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    hist->GetXaxis()->SetTitleSize(0.04);
    hist->GetYaxis()->SetTitle("Yield");
    hist->GetYaxis()->SetTitleSize(0.04);
    hist->DrawClone();
    TLatex label;
    label.SetTextAlign(22);
    label.DrawLatex(0.55, 3.0e4, "#eta");
    label.DrawLatex(0.77, 7.0e4, "#rho,#omega");
    label.DrawLatex(1.20, 4.0e4, "#phi");
    label.DrawLatex(4.40, 1.0e5, "J/#psi");
    label.DrawLatex(4.60, 1.0e4, "#psi'");
    label.DrawLatex(12.0, 2.0e4, "Y(1,2,3S)");
    label.DrawLatex(91.0, 1.5e4, "Z");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonmass.pdf");


    // print cut-flow report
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



    // ============================================================
    // Upsilon resonances: zoomed histogram
    // ============================================================

    c->Clear(); 
    c->SetLogx(0);
    c->SetLogy(0);
    h_upsilon->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon->GetXaxis()->SetTitleSize(0.04);
    h_upsilon->GetYaxis()->SetTitle("Events");
    h_upsilon->GetYaxis()->SetTitleSize(0.04);
    h_upsilon->DrawClone();
    label.SetNDC(false);
    label.SetTextAlign(22);
    label.SetTextSize(0.04);
    label.DrawLatex(9.15, 7.0e3, "Y(1S)");
    label.DrawLatex(10.02, 5.0e3, "Y(2S)");
    label.DrawLatex(10.36, 4.0e3, "Y(3S)");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Upsilon.pdf");



    // pdg values

    const double eta_mass = 0.547862;
    const double eta_width = 0.00000131;

    const double rho_mass = 0.77526;
    const double rho_width = 0.1471;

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

    // ============================================================
    // Rho meson: Breit-Wigner fit and convolution
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_rho->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_rho->GetYaxis()->SetTitle("Events");
    h_rho->GetXaxis()->SetTitleSize(0.04);
    h_rho->GetYaxis()->SetTitleSize(0.04);

    // breit-wigner
    TF1 *fit_rho = new TF1("fit_rho", "[0]*([1]*[1]*[2]*[2])/((x*x-[1]*[1])*(x*x-[1]*[1])+ x*x*x*x*[2]*[2]/([1]*[1]))+ [3] + [4]*x + [5]*x*x", 0.72, 0.84);
    fit_rho->SetParameters(h_rho->GetMaximum(),0.775,0.149,0.0, 0.0, 0.0);
    fit_rho->SetParLimits(1, 0.76, 0.8);
    fit_rho->SetParLimits(2, 0.01, 0.40);
    fit_rho->SetLineColor(kBlue);
    fit_rho->SetLineWidth(2);
    h_rho->Fit(fit_rho, "R");

    // convolution 
    TF1 *fit_rho_bwconv = new TF1(
        
        "fit_rho_bwconv",
        
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(x[0],p[1],0.7,0.85,p[2],p[3],1000);
            return p[0]*convolution + p[4] + p[5]*x[0] + p[6]*x[0]*x[0];    
        },

        0.72, 0.84, 7
    );    
    fit_rho_bwconv->SetParameters(1000.0, 0.77526, 0.1474, 0.03, 0.0,  0.0, 0.0);
    fit_rho_bwconv->SetParLimits(1, 0.76, 0.8);
    fit_rho_bwconv->SetParLimits(2, 0.001, 0.175);
    fit_rho_bwconv->SetParLimits(3, 0.001, 0.15);
    fit_rho_bwconv->SetLineColor(kRed);
    fit_rho_bwconv->SetLineWidth(2);
    h_rho->Fit(fit_rho_bwconv, "R");

    // extract parameters
    double rho_bw_mass  = fit_rho->GetParameter(1);
    double rho_bw_width = fit_rho->GetParameter(2);
    //double rho_bw_resolution   = 2.355*fit_rho->GetParameter(2);
    double rho_bw_conv_mass = fit_rho_bwconv->GetParameter(1);
    double rho_bw_conv_width = fit_rho_bwconv->GetParameter(2);
    double rho_bw_conv_resolution  = fit_rho_bwconv->GetParameter(3);
    double rho_bw_chi2 = fit_rho->GetChisquare();
    int rho_bw_ndf = fit_rho->GetNDF();
    double rho_bw_chi2ndf = rho_bw_chi2 / rho_bw_ndf;
    double rho_conv_chi2 = fit_rho_bwconv->GetChisquare();
    int rho_conv_ndf = fit_rho_bwconv->GetNDF();
    double rho_conv_chi2ndf = rho_conv_chi2 / rho_conv_ndf;

    h_rho->Draw("E");
    fit_rho->Draw("SAME");
    fit_rho_bwconv->Draw("SAME");
    TLegend *leg_rho = new TLegend(0.64, 0.48, 0.89, 0.85);
    leg_rho->SetBorderSize(0);
    leg_rho->SetFillStyle(0);
    leg_rho->SetTextSize(0.025);
    leg_rho->AddEntry((TObject*)nullptr,Form("  m_{#rho,PDG} = %.4f GeV", rho_mass), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #Gamma_{#rho,PDG} = %.4f GeV", rho_width), "");
    leg_rho->AddEntry(h_rho.GetPtr(), "CMS Data", "lep");
    leg_rho->AddEntry(fit_rho, "Breit-Wigner", "l");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #mu_{#rho} = %.4f GeV", rho_bw_mass), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #Gamma_{#rho} = %.4f GeV", rho_bw_width), "");
    //leg_rho->AddEntry((TObject*)nullptr,Form("  #sigma_{#rho} = %.4f GeV", rho_bw_resolution), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", rho_bw_chi2, rho_bw_ndf), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", rho_bw_chi2ndf), "");
    leg_rho->AddEntry(fit_rho_bwconv, "BW #otimes Gaussian", "l");
    leg_rho->AddEntry((TObject*)nullptr,Form("  m_{#rho} = %.4f GeV", rho_bw_conv_mass), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #Gamma_{#rho} = %.4f GeV", rho_bw_conv_width), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #sigma_{det} = %.4f GeV",rho_bw_conv_resolution), "");
    //leg_rho->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", rho_conv_chi2, rho_conv_ndf), "");
    leg_rho->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", rho_conv_chi2ndf), "");
    leg_rho->Draw();
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.025);
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Rho_fit.pdf");


    // ============================================================
    // Omega meson: Breit-Wigner fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_omega->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_omega->GetYaxis()->SetTitle("Events");
    h_omega->GetXaxis()->SetTitleSize(0.04);
    h_omega->GetYaxis()->SetTitleSize(0.04);

    // breit-wigner fit
    TF1 *fit_omega = new TF1("fit_omega","[0]*([1]*[1]*[2]*[2])/((x*x-[1]*[1])*(x*x-[1]*[1])+ x*x*x*x*[2]*[2]/([1]*[1]))+ [3] + [4]*x + [5]*x*x",0.72, 0.84);
    fit_omega->SetParameters(h_omega->GetMaximum(),0.782,0.0085,0.0, 0.0, 0.0);
    fit_omega->SetParLimits(1, 0.76, 0.80);
    fit_omega->SetParLimits(2, 0.001, 0.05);
    fit_omega->SetLineColor(kBlue);
    fit_omega->SetLineWidth(2);
    h_omega->Fit(fit_omega, "R");

    // convolution 
    TF1 *fit_omega_bwconv = new TF1(
        
        "fit_omega_bwconv",
        
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(x[0],p[1],0.72,0.84,p[2],p[3],1000);
            return p[0]*convolution + p[4] + p[5]*x[0] + p[6]*x[0]*x[0];    
        },

        0.72, 0.84, 7
    );    
    fit_omega_bwconv->SetParameters(1000.0, 0.78266, 0.00868, 0.03, 0.0,  0.0, 0.0);
    fit_omega_bwconv->SetParLimits(1, 0.70, 0.85);
    fit_omega_bwconv->SetParLimits(2, 0.001, 0.05);
    fit_omega_bwconv->SetParLimits(3, 0.001, 0.15);
    fit_omega_bwconv->SetLineColor(kRed);
    fit_omega_bwconv->SetLineWidth(2);
    h_omega->Fit(fit_omega_bwconv, "R");

    // extract parameters
    double omega_bw_mass = fit_omega->GetParameter(1);
    double omega_bw_mass_err = fit_omega->GetParError(1);
    double omega_bw_width = fit_omega->GetParameter(2);
    double omega_bw_width_err = fit_omega->GetParError(2);
    double omega_bw_conv_mass = fit_omega_bwconv->GetParameter(1);
    double omega_bw_conv_mass_err = fit_omega_bwconv->GetParError(1);
    double omega_bw_conv_width = fit_omega_bwconv->GetParameter(2);
    double omega_bw_conv_width_err = fit_omega_bwconv->GetParError(2);
    double omega_bw_conv_resolution = fit_omega_bwconv->GetParameter(3);
    double omega_bw_conv_resolution_err = fit_omega_bwconv->GetParError(3);
    double omega_bw_chi2 = fit_omega->GetChisquare();
    int omega_bw_ndf = fit_omega->GetNDF();
    double omega_bw_chi2ndf = omega_bw_chi2 / omega_bw_ndf;
    double omega_conv_chi2 = fit_omega_bwconv->GetChisquare();
    int omega_conv_ndf = fit_omega_bwconv->GetNDF();
    double omega_conv_chi2ndf = omega_conv_chi2 / omega_conv_ndf;

    h_omega->Draw("E");
    fit_omega->Draw("SAME");
    fit_omega_bwconv->Draw("SAME");
    TLegend *leg_omega = new TLegend(0.59, 0.43, 0.89, 0.88);
    leg_omega->SetBorderSize(0);
    leg_omega->SetFillStyle(0);
    leg_omega->SetTextSize(0.025);
    // leg_omega->AddEntry((TObject*)nullptr,Form("  m_{#rho,PDG} = %.4f GeV", rho_mass), "");
    // leg_omega->AddEntry((TObject*)nullptr,Form("  #Gamma_{#rho,PDG} = %.4f GeV", rho_width), "");
    // leg_omega->AddEntry((TObject*)nullptr,Form("  m_{#omega,PDG} = %.4f GeV", omega_mass), "");
    // leg_omega->AddEntry((TObject*)nullptr,Form("  #Gamma_{#omgea,PDG} = %.4f GeV", omega_width), "");
    leg_omega->AddEntry(h_omega.GetPtr(), "CMS Data", "lep");
    leg_omega->AddEntry(fit_omega, "Breit-Wigner", "l");
    leg_omega->AddEntry((TObject*)nullptr,Form("  M = %.4f #pm %.4f GeV", omega_bw_mass, omega_bw_mass_err), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #Gamma = %.4f #pm %.4f GeV", omega_bw_width, omega_bw_width_err), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", omega_bw_chi2, omega_bw_ndf), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", omega_bw_chi2ndf), "");
    leg_omega->AddEntry(fit_omega_bwconv, "BW #otimes Gaussian", "l");
    leg_omega->AddEntry((TObject*)nullptr,Form("  M = %.4f #pm %.4f GeV", omega_bw_conv_mass, omega_bw_conv_mass_err), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #Gamma = %.4f #pm %.4f GeV", omega_bw_conv_width, omega_bw_conv_width_err), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #sigma_{det} = %.4f #pm %.4f GeV", omega_bw_conv_resolution, omega_bw_conv_resolution_err), "");
    //leg_omega->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", omega_conv_chi2, omega_conv_ndf), "");
    leg_omega->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", omega_conv_chi2ndf), "");
    leg_omega->Draw();
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.025);
    label.DrawLatex(0.14, 0.82, Form("PDG #rho mass = %.4f GeV", rho_mass));
    label.DrawLatex(0.14, 0.78, Form("PDG #rho width = %.4f GeV", rho_width));
    label.DrawLatex(0.14, 0.72, Form("PDG #omega mass = %.4f GeV", omega_mass));
    label.DrawLatex(0.14, 0.68, Form("PDG #omega width = %.4f GeV", omega_width));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Omega_fit.pdf");

    // ============================================================
    // J/psi resonance: Gaussian signal 
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_jpsi->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_jpsi->GetXaxis()->SetTitleSize(0.04);
    h_jpsi->GetYaxis()->SetTitle("Events");
    h_jpsi->GetYaxis()->SetTitleSize(0.04);

    // gaussian fit
    TF1 *fit_jpsi_gauss = new TF1("fit_jpsi","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",2.9,3.3); 
    fit_jpsi_gauss->SetParameters(h_jpsi->GetMaximum(),3.0969,0.03,0.0,0.0,0.0);
    fit_jpsi_gauss->SetLineColor(kBlue);
    fit_jpsi_gauss->SetLineWidth(2);
    fit_jpsi_gauss->SetParameters(h_jpsi->GetMaximum(),3.0969,0.03);
    h_jpsi->Fit(fit_jpsi_gauss, "R");
    // convolution 
    TF1 *fit_jpsi_bwconv = new TF1(
        
        "fit_jpsi_bwconv",
        
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(x[0],p[1],2.8,3.4,p[2],p[3],100000);
            return p[0]*convolution + p[4] + p[5]*x[0] + p[6]*x[0]*x[0];    
        },

        2.9, 3.3, 7
    );    
    fit_jpsi_bwconv->SetParameters(1000.0, 3.096900, 0.0000926, 0.03, 0.0,  0.0, 0.0);
    fit_jpsi_bwconv->SetParLimits(1, 3.05, 3.15);
    fit_jpsi_bwconv->SetParLimits(2, 0.000001, 0.3);
    fit_jpsi_bwconv->SetParLimits(3, 0.001, 0.15);
    fit_jpsi_bwconv->SetLineColor(kRed);
    fit_jpsi_bwconv->SetLineWidth(2);
    h_jpsi->Fit(fit_jpsi_bwconv, "R");

    // extract parameters
    double jpsi_gauss_mean  = fit_jpsi_gauss->GetParameter(1);
    double jpsi_gauss_mean_err = fit_jpsi_gauss->GetParError(1);
    double jpsi_gauss_sigma = fit_jpsi_gauss->GetParameter(2);
    double jpsi_gauss_sigma_err = fit_jpsi_gauss->GetParError(2);
    double jpsi_bw_mass = fit_jpsi_bwconv->GetParameter(1);
    double jpsi_bw_mass_err = fit_jpsi_bwconv->GetParError(1);
    double jpsi_bw_width = fit_jpsi_bwconv->GetParameter(2);
    double jpsi_bw_width_err = fit_jpsi_bwconv->GetParError(2);
    double jpsi_bw_resolution  = fit_jpsi_bwconv->GetParameter(3);
    double jpsi_bw_resolution_err  = fit_jpsi_bwconv->GetParError(3);
    double jpsi_gauss_chi2 = fit_jpsi_gauss->GetChisquare();
    int jpsi_gauss_ndf = fit_jpsi_gauss->GetNDF();
    double jpsi_gauss_chi2ndf = jpsi_gauss_chi2 / jpsi_gauss_ndf;
    double jpsi_bwconv_chi2 = fit_jpsi_bwconv->GetChisquare();
    int jpsi_bwconv_ndf = fit_jpsi_bwconv->GetNDF();
    double jpsi_conv_chi2ndf = jpsi_bwconv_chi2 / jpsi_bwconv_ndf;


    h_jpsi->Draw("E");
    fit_jpsi_gauss->Draw("SAME");
    fit_jpsi_bwconv->Draw("SAME");
    TLegend *leg_jpsi = new TLegend(0.55, 0.48, 0.89, 0.85);
    leg_jpsi->SetBorderSize(0);
    leg_jpsi->SetFillStyle(0);
    leg_jpsi->SetTextSize(0.025);
    //leg_jpsi->AddEntry((TObject*)nullptr,Form("  m_{J/#psi,PDG} = %.4f GeV", jpsi_mass), "");
    //leg_jpsi->AddEntry((TObject*)nullptr,Form("  #Gamma_{J/#psi,PDG} = %.4f GeV", jpsi_width), "");
    leg_jpsi->AddEntry(h_jpsi.GetPtr(), "CMS Data", "lep");
    leg_jpsi->AddEntry(fit_jpsi_gauss, "Gaussian", "l");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #mu_{J/#psi} = %.4f GeV", jpsi_gauss_mean), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #mu_{J/#psi} = %.4f #pm %.4f GeV", jpsi_gauss_mean, jpsi_gauss_mean_err), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #sigma_{J/#psi} = %.4f #pm %.4f GeV", jpsi_gauss_sigma, jpsi_gauss_sigma_err), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", jpsi_gauss_chi2, jpsi_gauss_ndf), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", jpsi_gauss_chi2ndf), "");
    leg_jpsi->AddEntry(fit_jpsi_bwconv, "BW #otimes Gaussian", "l");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  M_{J/#psi} = %.4f #pm %.4f GeV", jpsi_bw_mass, jpsi_bw_mass_err), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #Gamma_{J/#psi} = %.4f #pm %.4f GeV", jpsi_bw_width, jpsi_bw_width_err), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #sigma_{det} = %.4f #pm %.4f GeV",jpsi_bw_resolution, jpsi_bw_resolution_err), ""); 
    //leg_jpsi->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", jpsi_bwconv_chi2, jpsi_bwconv_ndf), "");
    leg_jpsi->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", jpsi_conv_chi2ndf), "");
    leg_jpsi->Draw();
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.025);
    label.DrawLatex(0.14, 0.82, Form("PDG J/#psi mass = %.4f GeV", jpsi_mass));
    label.DrawLatex(0.14, 0.78, Form("PDG J/#psi width = %.4f GeV", jpsi_width));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Jpsi_fit.pdf");  

    // ============================================================
    // Z resonance: Gaussian vs relativistic BW convolved with Gaussian
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_z->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_z->GetXaxis()->SetTitleSize(0.04);
    h_z->GetYaxis()->SetTitle("Events");
    h_z->GetYaxis()->SetTitleSize(0.04);

    // gaussian signal + quadratic background
    TF1 *fit_z_gauss = new TF1("fit_z_gauss","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",80.0, 102.0);
    fit_z_gauss->SetParameters(h_z->GetMaximum(),91.2,2.0,0.0,0.0,0.0);
    fit_z_gauss->SetLineColor(kBlue);
    fit_z_gauss->SetLineWidth(2);
    h_z->Fit(fit_z_gauss, "R");

    // convolution signal + quadratic background
    TF1 *fit_z_bwconv = new TF1(
        
        "fit_z_bwconv",
        
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(x[0],p[1],60,120,p[2],p[3],1000);
            return p[0]*convolution + p[4] + p[5]*x[0] + p[6]*x[0]*x[0];    
        },

        80.0, 102.0, 7
    );
    fit_z_bwconv->SetParameters(1000.0, 91.2, 2.495, 1.5, 0.0,  0.0, 0.0);
    fit_z_bwconv->SetParLimits(1, 85.0, 97.0);
    fit_z_bwconv->SetParLimits(2, 0.1, 10.0);
    fit_z_bwconv->SetParLimits(3, 0.025, 5.0);
    fit_z_bwconv->SetLineColor(kRed);
    fit_z_bwconv->SetLineWidth(2);
    h_z->Fit(fit_z_bwconv, "R");


    // extract parameters

    double z_gauss_mean  = fit_z_gauss->GetParameter(1);
    double z_gauss_mean_err = fit_z_gauss->GetParError(1);
    double z_gauss_sigma = fit_z_gauss->GetParameter(2);
    double z_gauss_sigma_err = fit_z_gauss->GetParError(2);
    double z_bw_mass = fit_z_bwconv->GetParameter(1);
    double z_bw_mass_err = fit_z_bwconv->GetParError(1);
    double z_bw_width = fit_z_bwconv->GetParameter(2);
    double z_bw_width_err = fit_z_bwconv->GetParError(2);
    double z_bw_resolution  = fit_z_bwconv->GetParameter(3);
    double z_bw_resolution_err  = fit_z_bwconv->GetParError(3);
    double z_gauss_chi2 = fit_z_gauss->GetChisquare();
    int z_gauss_ndf = fit_z_gauss->GetNDF();
    double z_gauss_chi2ndf = z_gauss_chi2 / z_gauss_ndf;
    double z_bwconv_chi2 = fit_z_bwconv->GetChisquare();
    int z_bwconv_ndf = fit_z_bwconv->GetNDF();
    double z_conv_chi2ndf = z_bwconv_chi2 / z_bwconv_ndf;

    h_z->Draw("E");
    fit_z_gauss->Draw("SAME");
    fit_z_bwconv->Draw("SAME");
    TLegend *leg_z = new TLegend(0.57, 0.48, 0.89, 0.85);
    leg_z->SetBorderSize(0);
    leg_z->SetFillStyle(0);
    leg_z->SetTextSize(0.025);
    //leg_z->AddEntry((TObject*)nullptr,Form("  m_{Z,PDG} = %.4f GeV", z_mass), "");
    //leg_z->AddEntry((TObject*)nullptr,Form("  #Gamma_{Z,PDG} = %.4f GeV", z_width), "");
    leg_z->AddEntry(h_z.GetPtr(), "CMS Data", "lep");
    leg_z->AddEntry(fit_z_gauss, "Gaussian", "l");
    leg_z->AddEntry((TObject*)nullptr,Form("  #mu_{Z} = %.4f #pm %.4f GeV", z_gauss_mean, z_gauss_mean_err), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #sigma_{Z} = %.4f #pm %.4f GeV", z_gauss_sigma, z_gauss_sigma_err), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", z_gauss_chi2, z_gauss_ndf), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", z_gauss_chi2ndf), "");
    leg_z->AddEntry(fit_z_bwconv, "BW #otimes Gaussian", "l");
    leg_z->AddEntry((TObject*)nullptr,Form("  M_{Z} = %.4f #pm %.4f GeV", z_bw_mass, z_bw_mass_err), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #Gamma_{Z} = %.4f #pm %.4f GeV", z_bw_width, z_bw_width_err), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #sigma_{det} = %.4f #pm %.4f GeV",z_bw_resolution, z_bw_resolution_err), ""); 
    leg_z->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f/%d", z_bwconv_chi2, z_bwconv_ndf), "");
    leg_z->AddEntry((TObject*)nullptr,Form("  #chi^{2}/ndf = %.2f", z_conv_chi2ndf), "");
    leg_z->Draw();
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.025);
    label.DrawLatex(0.14, 0.82, Form("PDG Z mass = %.4f GeV", z_mass));
    label.DrawLatex(0.14, 0.78, Form("PDG Z width = %.4f GeV", z_width));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Z_fit_comparison.pdf");

}


int main() 
{
    dimuonmass();
}



