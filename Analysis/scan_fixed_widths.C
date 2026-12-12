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
#include <vector>
#include <string>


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
double relBWGaussianConvolution(double m, double M, const double xmin, const double xmax, double Gamma,double sigma)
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

// data structure to store fit configuration
struct WidthScanConfig 
{
    std::string name; // name of resonance
    std::string title; // name of resonance scan 
    int bins; // histogram bins
    double fitLow; // lower bound fit
    double fitHigh; // upper bound fit  
    double convLow; // lower bound convolution integration
    double convHigh; // upper bound convolution integration
    double pdgWidth; 
    double scanLow; // lower bound width for scan
    double scanHigh; // upper bound width for scan
    double massGuess; // peak position based on PDG
    double massLow; // lower bound on mass range
    double massHigh; // upper bound on mass range
    double sigmaGuess; // detector resolution guess
    double sigmaLow; // lower bound on sigma range 
    double sigmaHigh; // upper bound on sigma range
    int integrationSteps; // number of steps for convolution integration 
};

// data structure to store the fit result 
struct WidthScanPoint 
{
    double gamma; // width
    double chi2; // fit quality chi squared 
    double ndf; // number of fit parameters
    double chi2ndf; // reduced chi squared
    int fitStatus; // good fit vs bad fit
};


// fit histogram with convolution with fixed width 
WidthScanPoint fitAtFixedWidth(TH1D* hist, const WidthScanConfig& cfg, double gamma, int scanIndex)
{
    const std::string functionName = cfg.name + "_fixedWidthFit_" + std::to_string(scanIndex);

    // [0] normalization, [1] pole mass, [2] Gamma (fixed),
    // [3] Gaussian sigma, [4..6] quadratic background.
    TF1* fit = new TF1
    (
        functionName.c_str(),
        [cfg](double* x, double* p)
        {
            const double signal = relBWGaussianConvolution(
                x[0],
                p[1],
                cfg.convLow,
                cfg.convHigh,
                p[2],
                p[3],
                cfg.integrationSteps
            );

            return p[0] * signal
                + p[4]
                + p[5] * x[0]
                + p[6] * x[0] * x[0];
        },
        cfg.fitLow,
        cfg.fitHigh,
        7
    );

    // For very narrow states (especially J/psi), the unnormalized BW area is
    // proportional to Gamma. Scale the starting normalization accordingly.
    const double normStart = std::max(1.0, hist->GetMaximum()) * std::max(1.0, cfg.sigmaGuess / gamma);
    fit->SetParameters(normStart, cfg.massGuess,gamma, cfg.sigmaGuess, 0.0, 0.0, 0.0);
    fit->SetParLimits(0, 0.0, std::max(1.0e12, 100.0 * normStart));
    fit->SetParLimits(1, cfg.massLow, cfg.massHigh);
    fit->FixParameter(2, gamma);
    fit->SetParLimits(3, cfg.sigmaLow, cfg.sigmaHigh);

    // S: return fit result; Q: quiet; R: use TF1 range; 0: do not draw;
    // N: do not attach the temporary function to the histogram.
    TFitResultPtr result = hist->Fit(fit, "SQRN0");

    WidthScanPoint point;
    point.gamma = gamma;
    point.chi2 = fit->GetChisquare();
    point.ndf = fit->GetNDF();
    if (point.ndf > 0.0) 
    {
        point.chi2ndf = point.chi2 / point.ndf;
    }
    else 
    {
        point.chi2ndf = std::numeric_limits<double>::quiet_NaN();
    }
    point.fitStatus = static_cast<int>(result);

    delete fit;
    return point;
}

// function to generate sample widths to evaluate fit over 
std::vector<double> sampleWidths(double low, double high, double pdgWidth, int nSteps)
{
    std::vector<double> values;
    values.reserve(nSteps + 1);
    for (int i = 0; i < nSteps; ++i)
    {
        values.push_back(low + (high - low) * i / (nSteps - 1));
    }
    // ensure the PDG value is sampled exactly
    values.push_back(pdgWidth); 
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end(),
        [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
        values.end());
    return values;
}

// run width scan, args are histogram and the scan configuration

void runWidthScan(TH1D* hist, const WidthScanConfig& cfg)
{
    // generate sample widths in PDG region
    const std::vector<double> widths = sampleWidths(cfg.scanLow, cfg.scanHigh, cfg.pdgWidth, 41);
    std::vector<WidthScanPoint> points;
    points.reserve(widths.size());

    // generate fits for each of sample widths 
    std::cout << "\nScanning " << cfg.name << " fixed width...\n";
    for (std::size_t i = 0; i < widths.size(); ++i) 
    {
        // fit
        WidthScanPoint p = fitAtFixedWidth(hist, cfg, widths[i], static_cast<int>(i));
        // save output parameters 
        points.push_back(p);
        std::cout << std::scientific << std::setprecision(6)
            << "Gamma = " << p.gamma
            << " GeV, chi2/NDF = " << p.chi2ndf
            << " (chi2=" << p.chi2 << ", NDF=" << p.ndf
            << ", fit status=" << p.fitStatus << ")\n";
    }
 
    //  graph of chi-squared/NDF versus fixed intrinsic width
    TGraph* graph = new TGraph();

    graph->SetName((cfg.name + "_chi2ndf_vs_width").c_str());
    graph->SetTitle((cfg.title +";Fixed intrinsic width #Gamma (GeV);#chi^{2}/NDF").c_str());

    int graphPoint = 0;
    for (const auto& p : points)
    {
        // only include successful fits with valid chi-squared values
        if (p.fitStatus == 0 && std::isfinite(p.chi2ndf))
        {
            graph->SetPoint(graphPoint, p.gamma, p.chi2ndf);
            ++graphPoint;
        }
    }

    graph->SetLineWidth(2);
    graph->SetLineColor(kBlue + 1);
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(0.75);
    graph->SetMarkerColor(kBlue + 1);

    // find the minimum chi-squared/NDF
    double minChi2Ndf = std::numeric_limits<double>::infinity();
    double bestGamma = cfg.pdgWidth;
    for (const auto& p : points)
    {
        if (p.fitStatus == 0 && std::isfinite(p.chi2ndf) && p.chi2ndf < minChi2Ndf)
        {
            minChi2Ndf = p.chi2ndf;
            bestGamma = p.gamma;
        }
    }

    TCanvas* canvas = new TCanvas((cfg.name + "_widthScanCanvas").c_str(),cfg.title.c_str(), 900, 650);
    canvas->SetLeftMargin(0.13);
    canvas->SetBottomMargin(0.13);
    graph->Draw("ALP");
    graph->GetXaxis()->SetTitleSize(0.045);
    graph->GetYaxis()->SetTitleSize(0.045);
    graph->GetXaxis()->SetLabelSize(0.04);
    graph->GetYaxis()->SetLabelSize(0.04);
    const double yMin = graph->GetYaxis()->GetXmin();
    const double yMax = graph->GetYaxis()->GetXmax();
    TLine* pdgLine = new TLine(cfg.pdgWidth, yMin, cfg.pdgWidth, yMax);
    pdgLine->SetLineColor(kRed + 1);
    pdgLine->SetLineStyle(2);
    pdgLine->SetLineWidth(2);
    pdgLine->Draw("SAME");
    TLegend* legend = new TLegend(0.56, 0.76, 0.88, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(graph, "Fixed-width fit scan", "lp");
    legend->AddEntry(pdgLine, "PDG width", "l");
    legend->Draw();
    TLatex label;
    label.SetNDC(true);
    label.SetTextFont(42);
    label.SetTextSize(0.032);
    label.DrawLatex(0.14, 0.92, "CMS 2012 DoubleMuParked");
    label.DrawLatex(0.14, 0.86,Form("PDG #Gamma = %.6g GeV", cfg.pdgWidth));

    if (std::isfinite(minChi2Ndf))
    {
        label.DrawLatex(0.14, 0.81,Form("Minimum: #Gamma = %.6g GeV, #chi^{2}/NDF = %.3f",bestGamma, minChi2Ndf));
    }

    canvas->SaveAs(("widthScan_" + cfg.name + ".pdf").c_str());

    std::cout << "Best successful scan point for " << cfg.name
        << ": Gamma = " << std::setprecision(8) << bestGamma
        << " GeV, chi2/NDF = " << minChi2Ndf << "\n"
        << "Saved widthScan_" << cfg.name << ".pdf\n";

    delete legend;
    delete pdgLine;
    delete canvas;
    delete graph;

}

void scan_fixed_widths()
{
    ROOT::EnableImplicitMT();
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");
    auto df_2mu = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");
    auto df_os = df_2mu.Filter("Muon_charge[0] != Muon_charge[1]","Events with two muons of opposite charge");
    auto df_mass = df_os.Define("Dimuon_mass", invariantmass, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});
    auto report = df_mass.Report();

    // histograms
    auto h_rhoOmega = df_mass.Histo1D({"h_rhoOmega", "Combined #rho/#omega region; m_{#mu#mu} (GeV); Events",500, 0.72, 0.84}, "Dimuon_mass");
    auto h_jpsi = df_mass.Histo1D({"h_jpsi_scan", "J/#psi; m_{#mu#mu} (GeV); Events",600, 2.9, 3.3}, "Dimuon_mass");
    auto h_z = df_mass.Histo1D({"h_z_scan", "Z; m_{#mu#mu} (GeV); Events",1000, 80.0, 100.0}, "Dimuon_mass");

    // generate structs of fit configuration info (PDG widths and intervals)
    const WidthScanConfig rhoCfg = 
    {
        "Rho", "#rho-width hypothesis in combined #rho/#omega spectrum",
        500, 0.72, 0.84, 0.55, 1.00,
        0.1491, 0.10, 0.20,
        0.77526, 0.76, 0.80,
        0.025, 0.001, 0.15, 400
    };
    const WidthScanConfig omegaCfg = 
    {
        "Omega", "#omega-width hypothesis in combined #rho/#omega spectrum",
        500, 0.72, 0.84, 0.65, 0.95,
        0.00868, 0.003, 0.015,
        0.78266, 0.76, 0.80,
        0.025, 0.001, 0.15, 400
    };
    const WidthScanConfig jpsiCfg = 
    {
        "Jpsi", "J/#psi fixed intrinsic-width scan",
        600, 2.9, 3.3, 2.8, 3.4,
        0.0000926, 0.00001, 0.020,
        3.096900, 3.05, 3.15,
        0.030, 0.001, 0.15, 400
    };
    const WidthScanConfig zCfg = 
    {
        "Z", "Z-boson fixed intrinsic-width scan",
        1000, 80.0, 100.0, 60.0, 120.0,
        2.4952, 1.5, 3.5,
        91.1876, 85.0, 97.0,
        1.5, 0.1, 5.0, 600
    };

    // dereference RDataFrame histograms to get TH1D objects and scan with config info
    runWidthScan(h_rhoOmega.GetPtr(), rhoCfg);
    runWidthScan(h_rhoOmega.GetPtr(), omegaCfg);
    runWidthScan(h_jpsi.GetPtr(), jpsiCfg);
    runWidthScan(h_z.GetPtr(), zCfg);
}
