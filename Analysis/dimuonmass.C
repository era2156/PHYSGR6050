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
double relBWGaussianConvolution(double m, double M, const double xmin, const double xmax, double Gamma, double sigma)
{
    // number of integration steps (must be even)
    const int N = 1000;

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
    auto h_jpsi = df_mass.Histo1D({"Jpsi", "", 600, 2.8, 3.4},"Dimuon_mass");
    auto h_z = df_mass.Histo1D({"z", "", 1000, 80.0, 100.0},"Dimuon_mass");
    auto h_rho = df_mass.Histo1D({"rho", "", 500, 0.60, 0.95},"Dimuon_mass");
    auto h_omega = df_mass.Histo1D({"omega", "", 500, 0.74, 0.82},"Dimuon_mass");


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

    // ============================================================
    // Rho meson: Breit-Wigner fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_rho->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_rho->GetYaxis()->SetTitle("Events");
    h_rho->GetXaxis()->SetTitleSize(0.04);
    h_rho->GetYaxis()->SetTitleSize(0.04);
    TF1 *fit_rho = new TF1("fit_rho", "[0]*([1]*[1]*[2]*[2])/((x*x-[1]*[1])*(x*x-[1]*[1])+ x*x*x*x*[2]*[2]/([1]*[1]))+ [3] + [4]*x + [5]*x*x", 0.60, 0.95);
    fit_rho->SetParameters(h_rho->GetMaximum(),0.775,0.149,0.0, 0.0, 0.0);
    fit_rho->SetParLimits(1, 0.65, 0.90);
    fit_rho->SetParLimits(2, 0.01, 0.40);
    fit_rho->SetLineColor(kRed);
    fit_rho->SetLineWidth(2);
    h_rho->Fit(fit_rho, "R");
    double rho_mass  = fit_rho->GetParameter(1);
    double rho_width = fit_rho->GetParameter(2);
    h_rho->Draw("E");
    fit_rho->Draw("SAME");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.82,Form("M_{#rho} = %.4f GeV", rho_mass));
    label.DrawLatex(0.15, 0.76,Form("#Gamma_{#rho} = %.4f GeV", rho_width));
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
    TF1 *fit_omega = new TF1("fit_omega","[0]*([1]*[1]*[2]*[2])/((x*x-[1]*[1])*(x*x-[1]*[1])+ x*x*x*x*[2]*[2]/([1]*[1]))+ [3] + [4]*x + [5]*x*x",0.74, 0.82);
    fit_omega->SetParameters(h_omega->GetMaximum(),0.782,0.0085,0.0, 0.0, 0.0);
    fit_omega->SetParLimits(1, 0.76, 0.80);
    fit_omega->SetParLimits(2, 0.001, 0.05);
    fit_omega->SetLineColor(kRed);
    fit_omega->SetLineWidth(2);
    h_omega->Fit(fit_omega, "R");
    double omega_mass  = fit_omega->GetParameter(1);
    double omega_width = fit_omega->GetParameter(2);
    h_omega->Draw("E");
    fit_omega->Draw("SAME");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.82, Form("M_{#omega} = %.4f GeV", omega_mass));
    label.DrawLatex(0.15, 0.76, Form("#Gamma_{#omega} = %.4f GeV", omega_width));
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
    //TF1 *fit_jpsi = new TF1("fit_jpsi", "gaus", 2.95, 3.20);
    TF1 *fit_jpsi = new TF1("fit_jpsi","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",2.8,3.4); 
    fit_jpsi->SetLineColor(kRed);
    fit_jpsi->SetLineWidth(2);
    fit_jpsi->SetParameters(h_jpsi->GetMaximum(),3.0969,0.03);
    h_jpsi->Fit(fit_jpsi, "R");
    double jpsi_mean  = fit_jpsi->GetParameter(1);
    double jpsi_sigma = fit_jpsi->GetParameter(2);
    double jpsi_fwhm  = 2.355 * jpsi_sigma;
    h_jpsi->Draw();
    fit_jpsi->Draw("SAME");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.82,Form("m_{J/#psi} = %.5f GeV", jpsi_mean));
    label.DrawLatex(0.15, 0.76, Form("#sigma_{J/#psi} = %.5f GeV", jpsi_sigma));
    //label.DrawLatex(0.15, 0.70,Form("FWHM_{J/#psi} = %.5f GeV", jpsi_fwhm));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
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
    TF1 *fit_z_gauss = new TF1("fit_z_gauss","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",80.0, 100.0);
    fit_z_gauss->SetParameters(h_z->GetMaximum(),91.2,2.0,0.0,0.0);
    fit_z_gauss->SetLineColor(kBlue);
    fit_z_gauss->SetLineWidth(2);
    fit_z_gauss->SetLineStyle(2);
    h_z->Fit(fit_z_gauss, "R");

    // convolution signal + quadratic background
    TF1 *fit_z_bwconv = new TF1(
        
        "fit_z_bwconv",
        
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(x[0],p[1],60,120,p[2],p[3]);
            return p[0]*convolution + p[4] + p[5]*x[0] + p[6]*x[0]*x[0];    
        },

        80.0, 100.0, 7
    );
    fit_z_bwconv->SetParameters(1000.0, 91.2, 2.495, 1.5, 0.0,  0.0, 0.0);
    fit_z_bwconv->SetParLimits(1, 85.0, 97.0);
    fit_z_bwconv->SetParLimits(2, 0.1, 10.0);
    fit_z_bwconv->SetParLimits(3, 0.1, 5.0);
    fit_z_bwconv->SetLineColor(kRed);
    fit_z_bwconv->SetLineWidth(2);
    h_z->Fit(fit_z_bwconv, "R");


    // extract parameters
    double z_gauss_mean  = fit_z_gauss->GetParameter(1);
    double z_gauss_sigma = fit_z_gauss->GetParameter(2);
    double z_resolution   = fit_z_bwconv->GetParameter(3);
    double z_bw_mass = fit_z_bwconv->GetParameter(1);
    double z_bw_width = fit_z_bwconv->GetParameter(2);
    double z_resolution_error  = fit_z_bwconv->GetParameter(3);

    h_z->Draw("E");
    fit_z_gauss->Draw("SAME");
    fit_z_bwconv->Draw("SAME");
    // TLegend *leg = new TLegend(0.65, 0.68, 0.88, 0.84);
    // leg->SetBorderSize(0);
    // leg->SetFillStyle(0);
    // leg->AddEntry(h_z.GetPtr(), "CMS Data", "lep");
    // leg->AddEntry(fit_z_gauss, "Gaussian + quadratic background", "l");
    // leg->AddEntry(fit_z_bwconv, "Relativistic BW #otimes Gaussian", "l");
    // leg->Draw();
    // label.SetNDC(true);
    // label.SetTextAlign(11);
    // label.SetTextSize(0.025);
    // label.DrawLatex(0.15, 0.82,Form("Gaussian #mu_{Z} = %.3f GeV", z_gauss_mean));
    // label.DrawLatex(0.15, 0.77,Form("Gaussian #sigma_{Z} = %.3f GeV", z_gauss_sigma));
    // label.DrawLatex(0.15, 0.72,Form("Gaussian FWHM = %.3f GeV", 2.355 * z_gauss_sigma));
    // label.DrawLatex(0.15, 0.62,Form("BW m_{Z} = %.3f GeV", z_bw_mass));
    // label.DrawLatex(0.15, 0.57,Form("BW FWHM #Gamma_{Z} = %.3f GeV", z_bw_width));
    // label.DrawLatex(0.15, 0.52,Form("BW detector resolution #sigma = %.3f #pm %.3f GeV",z_resolution, z_resolution_error));
    // label.DrawLatex(0.10, 0.92,"#bf{CMS 2012 DoubleMuParked}");
    // label.SetTextAlign(31);
    // label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    // c->SaveAs("dimuonSpectrum_Z_fit_comparison.pdf");
    TLegend *leg = new TLegend(0.65, 0.48, 0.89, 0.85);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.025);
    leg->AddEntry(h_z.GetPtr(), "CMS Data", "lep");
    leg->AddEntry(fit_z_gauss, "Gaussian", "l");
    leg->AddEntry((TObject*)nullptr,Form("  #mu_{Z} = %.3f GeV", z_gauss_mean), "");
    leg->AddEntry((TObject*)nullptr,Form("  #sigma_{Z} = %.3f GeV", z_gauss_sigma), "");
    leg->AddEntry((TObject*)nullptr,Form("  FWHM = %.3f GeV", 2.355*z_gauss_sigma), "");
    leg->AddEntry(fit_z_bwconv, "BW #otimes Gaussian", "l");
    leg->AddEntry((TObject*)nullptr,Form("  m_{Z} = %.3f GeV", z_bw_mass), "");
    leg->AddEntry((TObject*)nullptr,Form("  #Gamma_{Z} = %.3f GeV", z_bw_width), "");
    leg->AddEntry((TObject*)nullptr,Form("  #sigma_{det} = %.3f GeV",z_resolution), "");
    leg->Draw();
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.025);
    label.DrawLatex(0.15, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Z_fit_comparison.pdf");

}


int main() 
{
    dimuonmass();
}



