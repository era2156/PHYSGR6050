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
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TLine.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <iostream>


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

 const WidthScanConfig jpsiCfg = 
    {
        "Jpsi", "J/#psi fixed intrinsic-width scan",
        600, 2.9, 3.3, 2.8, 3.4,
        0.0000926, 0.00001, 0.020,
        3.096900, 3.05, 3.15,
        0.030, 0.001, 0.15, 100000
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
    const int nScanPoints = (cfg.name == "Jpsi") ? 15 : 41;
    const std::vector<double> widths = sampleWidths(cfg.scanLow, cfg.scanHigh, cfg.pdgWidth, nScanPoints);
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
    
    // ============================================================
    // Graph of chi-squared/NDF versus fixed intrinsic width
    // ============================================================

    // Separate successfully converged fits from unsuccessful fits
    TGraph* successfulGraph = new TGraph();
    TGraph* failedGraph = new TGraph();
    successfulGraph->SetName((cfg.name + "_successful_scan").c_str());
    failedGraph->SetName((cfg.name + "_failed_scan").c_str());
    int successfulPoint = 0;
    int failedPoint = 0;

    // Vertical axis range is set by GOOD fits only
    double graphYMin = std::numeric_limits<double>::infinity();
    double graphYMax = -std::numeric_limits<double>::infinity();
    // range of all finite points (used only as a fallback)
    double allYMin = std::numeric_limits<double>::infinity();
    double allYMax = -std::numeric_limits<double>::infinity();

    for (const auto& p : points)
    {
        if (!(p.ndf > 0.0 && std::isfinite(p.chi2ndf))) continue;

        allYMin = std::min(allYMin, p.chi2ndf);
        allYMax = std::max(allYMax, p.chi2ndf);

        if (p.fitStatus == 0)
        {
            successfulGraph->SetPoint(successfulPoint, p.gamma, p.chi2ndf);
            ++successfulPoint;
            graphYMin = std::min(graphYMin, p.chi2ndf);
            graphYMax = std::max(graphYMax, p.chi2ndf);
        }
        else
        {
            failedGraph->SetPoint(failedPoint, p.gamma, p.chi2ndf);
            ++failedPoint;
        }
    }

    // fallback: with no good fits, use all points so the plot isn't empty
    if (successfulPoint == 0)
    {
        graphYMin = allYMin;
        graphYMax = allYMax;
    }

    successfulGraph->SetLineWidth(2);
    successfulGraph->SetLineColor(kBlue + 1);
    successfulGraph->SetMarkerStyle(20);
    successfulGraph->SetMarkerSize(0.85);
    successfulGraph->SetMarkerColor(kBlue + 1);

    failedGraph->SetLineWidth(1);
    failedGraph->SetLineColor(kRed + 1);
    failedGraph->SetMarkerStyle(24);
    failedGraph->SetMarkerSize(0.85);
    failedGraph->SetMarkerColor(kRed + 1);


    // Find minimum chi-squared/NDF among successful fits only
    double minChi2Ndf = std::numeric_limits<double>::infinity();
    double bestGamma = cfg.pdgWidth;

    for (const auto& p : points)
    {
        if (p.fitStatus == 0 && p.ndf > 0.0 &&
            std::isfinite(p.chi2ndf) && p.chi2ndf < minChi2Ndf)
        {
            minChi2Ndf = p.chi2ndf;
            bestGamma = p.gamma;
        }
    }


    // Create canvas
    TCanvas* canvas = new TCanvas((cfg.name + "_widthScanCanvas").c_str(),cfg.title.c_str(), 900, 650);
    canvas->SetLeftMargin(0.13);
    canvas->SetBottomMargin(0.13);
    canvas->SetTopMargin(0.20);
    canvas->SetRightMargin(0.05);

    if (successfulPoint + failedPoint > 0)
    {
        // Draw all finite points, distinguishing successful from failed fits
        TMultiGraph* multiGraph = new TMultiGraph();

        multiGraph->SetTitle((cfg.title + ";Fixed intrinsic width #Gamma (GeV);#chi^{2}/NDF").c_str());

        if (successfulPoint > 0)
        {
            multiGraph->Add(successfulGraph, "LP");
        }

        if (failedPoint > 0)
        {
            multiGraph->Add(failedGraph, "P");
        }

        // Vertical range set by the good fits; failed points above it are clipped
        double yPadding = 0.20 * (graphYMax - graphYMin);
        if (yPadding <= 0.0)
        {
            yPadding = 0.1 * std::max(1.0, std::abs(graphYMax));
        }

        multiGraph->SetMinimum(std::max(0.0, graphYMin - yPadding));
        multiGraph->SetMaximum(graphYMax + yPadding);

        multiGraph->Draw("A");

        multiGraph->GetXaxis()->SetLimits(cfg.scanLow, cfg.scanHigh);
        multiGraph->GetXaxis()->SetTitleSize(0.045);
        multiGraph->GetYaxis()->SetTitleSize(0.045);
        multiGraph->GetXaxis()->SetLabelSize(0.04);
        multiGraph->GetYaxis()->SetLabelSize(0.04);
        multiGraph->GetYaxis()->SetTitleOffset(1.2);

        // PDG intrinsic width
        double yMin = multiGraph->GetYaxis()->GetXmin();
        double yMax = multiGraph->GetYaxis()->GetXmax();

        TLine* pdgLine = new TLine(cfg.pdgWidth, yMin, cfg.pdgWidth, yMax);
        pdgLine->SetLineColor(kGreen + 2);
        pdgLine->SetLineStyle(2);
        pdgLine->SetLineWidth(2);
        pdgLine->Draw("SAME");

        // Legend (above the frame, below the "Minimum" text)
        TLegend* legend = new TLegend(0.70, 0.865, 0.95, 0.975);
        legend->SetNColumns(1);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.025);
        legend->SetMargin(0.20);

        if (successfulPoint > 0)
        {
            legend->AddEntry(successfulGraph, "Successful fits", "lp");
        }

        if (failedPoint > 0)
        {
            legend->AddEntry(failedGraph, "Unsuccessful fits", "p");
        }

        legend->AddEntry(pdgLine, "PDG width", "l");
        legend->Draw();

        // Plot title and annotations
        TLatex label;
        label.SetNDC(true);
        label.SetTextFont(42);
        label.SetTextAlign(11);

        // Main title
        label.SetTextSize(0.030);
        label.DrawLatex(0.13, 0.955, cfg.title.c_str());

        // Dataset information
        label.SetTextSize(0.027);
        label.DrawLatex(0.13, 0.915, "CMS 2012 DoubleMuParked");

        // Minimum chi-squared result
        if (std::isfinite(minChi2Ndf))
        {
            label.DrawLatex(
                0.13, 0.875,
                Form("Minimum: #Gamma = %.4g GeV,  #chi^{2}/NDF = %.3f",
                    bestGamma, minChi2Ndf));
        }
        else
        {
            label.DrawLatex(
                0.13, 0.875,
                "No successfully converged fits");
        }

        canvas->SaveAs(("widthScan_" + cfg.name + ".pdf").c_str());
    }
    else
    {
        std::cout << "No finite chi-squared values for " << cfg.name
                  << ". Cannot draw scan graph." << std::endl;

        TLatex label;
        label.SetNDC(true);
        label.DrawLatex(0.2, 0.5, "No finite fit results");
        canvas->SaveAs(("widthScan_" + cfg.name + ".pdf").c_str());
    }


    std::cout << "Successful fits: " << successfulPoint << std::endl;
    std::cout << "Unsuccessful fits: " << failedPoint << std::endl;

    if (std::isfinite(minChi2Ndf))
    {
        std::cout << "Best successful scan point for " << cfg.name
                  << ": Gamma = " << std::setprecision(8) << bestGamma
                  << " GeV, chi2/NDF = " << minChi2Ndf << "\n";
    }
    else
    {
        std::cout << "No successful scan point for " << cfg.name << "\n";
    }

    std::cout << "Saved widthScan_" << cfg.name << ".pdf\n";

    delete canvas;

}

void scan_fixed_widths()
{
    ROOT::EnableImplicitMT();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);          
    gStyle->SetOptFit(0);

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
        "Rho", "#rho width scan (#rho/#omega region)",
        500, 0.72, 0.84, 0.55, 1.00,
        0.1491, 0.10, 0.20,
        0.77526, 0.76, 0.80,
        0.025, 0.001, 0.15, 400
    };
    const WidthScanConfig omegaCfg = 
    {
        "Omega", "#omega width scan (#rho/#omega region)",
        500, 0.72, 0.84, 0.65, 0.95,
        0.00868, 0.003, 0.015,
        0.78266, 0.76, 0.80,
        0.025, 0.001, 0.15, 400
    };
    const WidthScanConfig zCfg = 
    {
        "Z", "Z-boson fixed intrinsic-width scan",
        1000, 80.0, 100.0, 60.0, 120.0,
        2.4952, 1.5, 5.5,
        91.1876, 85.0, 97.0,
        1.5, 0.1, 5.0, 600
    };
    const WidthScanConfig jpsiCfg = 
    {
        "Jpsi", "J/#psi fixed intrinsic-width scan",
        600, 2.9, 3.3, 2.8, 3.4,
        0.0000926, 0.00001, 0.020,
        3.096900, 3.05, 3.15,
        0.030, 0.001, 0.15, 100000
    };
    

    runWidthScan(h_z.GetPtr(), zCfg);
    runWidthScan(h_rhoOmega.GetPtr(), rhoCfg);
    runWidthScan(h_rhoOmega.GetPtr(), omegaCfg);
    //runWidthScan(h_jpsi.GetPtr(), jpsiCfg);
}