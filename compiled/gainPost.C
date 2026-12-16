/*
   read and fit gains from summary
   updated sept 16 2024
   updated June 14 2025!
   new version jan 12 2026
*/
#include <ctime>
#include <iostream>
#include "TDirectory.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TReadGains.hxx"

TFile *fin;
TFile *fout;
TString tag;
int fileIndex = 0; // index of current file in fileList, used to name output objects
TGraphErrors *absGain;
TReadGains *readGains;
/******/
std::vector<TH1D *> peakList;
std::vector<TH1D *> sumList;

TGraphErrors *fileSavedGain;
TGraphErrors *gNewGain;

std::vector<double> firstPeak;
std::vector<int> firstPeakChan;

std::vector<double> sipmSavedGain;
std::vector<double> sipmSavedGainError;
/* for gain graph */
std::vector<double> sipmGain;
std::vector<double> sipmGainError;
std::vector<double> sipmNumber;
std::vector<double> sipmNumberError;
std::vector<double> fSpeNumber;
std::vector<double> fSpeNumberError;
std::vector<double> fFitAdc;
std::vector<double> fFitAdcError;

std::string sdate;

/* gain vs file number, indexed [type][channel], type 0 = Sum, 1 = Peak */
std::vector<double> histFileNum[2][13];
std::vector<double> histFileNumError[2][13];
std::vector<double> histGain[2][13];
std::vector<double> histGainError[2][13];

/* QSum gain histograms for each channel, one per file, for overlay canvases */
std::vector<TH1D *> sumHistByFile[13];
std::vector<int> sumHistFileNum[13];

enum
{
  CHANNELS = 14,
  NONSUMCHANNELS = CHANNELS - 1
};

enum
{
  MAXPOINTS = 4
};
int colors[11] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 30, 40};

/*  start of code */
string currentDate()
{
  time_t rawtime;
  struct tm *timeinfo;
  time(&rawtime);
  timeinfo = localtime(&rawtime);
  char output[30];
  strftime(output, 30, "%Y-%m-%d-%H-%M", timeinfo);
  return string(output);
}

// remove noise
void removeNoise()
{
  // zero only nonTrigger
  for (unsigned ich = 0; ich < 9; ++ich)
  {
    int peakBin = peakList[ich]->FindBin(0.7 * readGains->sipmPeakGain[ich]);
    printf("MESSAGE ich %u peak nominal %f bin %i\n", ich, readGains->sipmPeakGain[ich], peakBin);
    for (int ibin = 0; ibin < peakBin; ++ibin)
    {
      peakList[ich]->SetBinContent(ibin, 10);
    }

    int sumBin = sumList[ich]->FindBin(0.5 * readGains->sipmSumGain[ich]);
    printf("MESSAGE ich %u sum nominal %f bin %i\n", ich, readGains->sipmSumGain[ich], sumBin);
    for (int ibin = 0; ibin < sumBin; ++ibin)
      sumList[ich]->SetBinContent(ibin, 10);
  }
}

int getChan(TH1D *h)
{
  TString hname(h->GetName());
  if (hname.Contains("_file"))
    hname = hname(0, hname.Index("_file"));
  int ichan = TString(hname(hname.Last('n') + 1, hname.Length())).Atoi();
  return ichan;
}

// Define a linear fit
double fline(double *x, double *par)
{
  return par[0] + x[0] * par[1];
}

int findPeakBin(TH1D *h, double fitStart, double fitEnd, double &integral)
{
  int ilow = h->FindBin(fitStart);
  int ihigh = h->FindBin(fitEnd);
  int ipeakBin = ilow;
  integral = 0;
  double ymax = h->GetBinContent(ilow);
  for (int i = ilow; i < ihigh; ++i)
  {
    integral += h->GetBinContent(i);
    if (h->GetBinContent(i) > ymax)
    {
      ymax = h->GetBinContent(i);
      ipeakBin = i;
    }
  }
  return ipeakBin;
}

void getHistosFromFile()
{
  // get histos from file
  TDirectory *gainSumDir = nullptr;
  fin->GetObject("gainDir", gainSumDir);

  //
  TIter next(gainSumDir->GetListOfKeys());
  TKey *key;
  while (TKey *key = (TKey *)next())
  {
    TClass *cl = gROOT->GetClass(key->GetClassName());

    if (!cl->InheritsFrom("TH1D"))
      continue;
    TH1D *h = (TH1D *)key->ReadObj();
    h->SetName(Form("%s_file%i", h->GetName(), fileIndex));
    h->SetDirectory(fout); // keep after fin is closed and write to output

    if (TString(h->GetName()).Contains("Peak"))
      peakList.push_back(h);

    if (TString(h->GetName()).Contains("Sum"))
      sumList.push_back(h);
  }
}

void doGains(TString type)
{
  firstPeak.clear();
  firstPeakChan.clear();
  // find first peaks
  cout << " do gains for type " << type << endl;
  if (type.Contains("Peak")) // for peak hits
  {
    for (unsigned i = 0; i < NONSUMCHANNELS; ++i)
    {
      firstPeak.push_back(peakList[i]->GetBinCenter(peakList[i]->GetMaximumBin()));
      firstPeakChan.push_back(getChan(peakList[i]));
    }
  }
  else // for sum hits
  {
    for (unsigned i = 0; i < NONSUMCHANNELS; ++i)
    {
      firstPeak.push_back(sumList[i]->GetBinCenter(sumList[i]->GetMaximumBin()));
      firstPeakChan.push_back(getChan(sumList[i]));
    }
  }

  for (unsigned i = 0; i < firstPeak.size(); ++i)
    printf(" MESSAGE type %s chan %i peak at %.2f\n", type.Data(), firstPeakChan[i], firstPeak[i]);

  // just do for chan 9 for starters
  // collect the points

  sipmGain.clear();
  sipmGainError.clear();
  sipmNumber.clear();
  sipmNumberError.clear();
  sipmGain.resize(NONSUMCHANNELS);
  sipmGainError.resize(NONSUMCHANNELS);
  sipmNumber.resize(NONSUMCHANNELS);
  sipmNumberError.resize(NONSUMCHANNELS);

  for (int i = 0; i < NONSUMCHANNELS; ++i)
  {

    // collect the points//
    int maxPoints = MAXPOINTS;
    if (i == 12)
      maxPoints = 1;

    fSpeNumber.clear();
    fSpeNumberError.clear();
    fFitAdc.clear();
    fFitAdcError.clear();
    // only peaks that pass the cuts are stored, so the graph has no empty points

    printf("MESSAGE for channel %i points %i:\n", i, maxPoints);
    // histogram to fit to from the appropriate list
    TH1D *hFit = peakList[i];
    if (type.Contains("Sum"))
      hFit = sumList[i];
    //

    unsigned nToFit = 0;
    double integral0 = 0;
    for (int ipeak = 0; ipeak < maxPoints; ++ipeak)
    {

      double width = 0;
      if (type.Contains("Sum"))
        width = 400;
      else
        width = 10;
      double fitStart = firstPeak[i] * double(ipeak + 1) - width;
      double fitEnd = firstPeak[i] * double(ipeak + 1) + width;
      int ipeakBin;
      if (ipeak == 0)
        ipeakBin = findPeakBin(hFit, fitStart, fitEnd, integral0);

      double integral = 0;
      ipeakBin = findPeakBin(hFit, fitStart, fitEnd, integral);
      if (integral == 0)
        continue;
      if (integral / integral0 < .01)
        continue;
      ++nToFit;
      fSpeNumber.push_back(ipeak + 1);
      fSpeNumberError.push_back(0);
      fFitAdc.push_back(hFit->GetBinLowEdge(ipeakBin));
      fFitAdcError.push_back(width / sqrt(integral)); // gaussian error sigma/sqrt(N)
      printf("\tPOINT ipeak %i wdith %f integral %f peak %f peakError %f\n", ipeak, width, integral, fFitAdc.back(), fFitAdcError.back());
      // printf("point %i %f %f peak bin %i val %f integral %f \n", ipeak, fitStart, fitEnd, ipeakBin, peakList[i]->GetBinLowEdge(ipeakBin), integral);
    }

    // fit the line

    /* collect list of ipeakBins for integral > something and fill a TGraphErrors
     */
    // printf("THEFIT type %s channel %i fit to %i points \n", type.Data(), i, nToFit);
    TGraphErrors *g = new TGraphErrors(nToFit, fSpeNumber.data(), fFitAdc.data(), fSpeNumberError.data(), fFitAdcError.data());
    g->SetName(Form("Graph%sChan%ipoints%i_file%i", type.Data(), i, nToFit, fileIndex));
    g->SetTitle(Form("Graph to fit for Chan%i %s", i, tag.Data()));
    // g->Print("all");
    fout->Append(g);

    // fit line
    if (nToFit > 1)
    {
      g->Fit("myLine", "Q");
      // g->GetHistogram()->GetListOfFunctions()->ls();
      TF1 *gFit = g->GetFunction("myLine");
      if (gFit != nullptr) // good fit
      {
        TCanvas *gcan = new TCanvas(Form("Gain%sMarkerChan%i_file%i", type.Data(), i, fileIndex), Form("%schan%i %s", type.Data(), i, tag.Data()));
        gPad->SetLogy(0);
        gStyle->SetOptFit();
        // g->GetHistogram()->GetXaxis()->SetRangeUser(0, 4);
        // g->GetHistogram()->GetYaxis()->SetRangeUser(0, 1.5E5);
        gFit->SetLineStyle(5);
        gFit->SetLineWidth(1);
        g->SetMarkerStyle(20);
        g->SetMarkerSize(.5);
        g->Draw("APE1");
        gFit->Draw("same");
        gPad->SetGrid();
        gcan->Print(".pdf");
        fout->Append(gcan);

        printf("\t %s LINEFIT %i slope %f error %f \n\n", type.Data(), i, gFit->GetParameter(1), gFit->GetParError(1));
        sipmGain[i] = gFit->GetParameter(1);
        sipmGainError[i] = gFit->GetParError(1);
        sipmNumber[i] = double(i);
        sipmNumberError[i] = 0;
      }
      else // fit fails
      {
        printf("line269 !!!!!! fit to myLine fails for hist %i \n", i);
        sipmGain[i] = firstPeak[i];
        sipmGainError[i] = 0;
        sipmNumber[i] = double(i);
        sipmNumberError[i] = 0;
      }
    }
    else if (nToFit == 1)
    { // if only 1 point, gain is peak position / PE number
      sipmGain[i] = fFitAdc[0] / fSpeNumber[0];
      sipmGainError[i] = fFitAdcError[0] / fSpeNumber[0];
      sipmNumber[i] = double(i);
      sipmNumberError[i] = 0;
      printf("\t %s LINEFIT only one point %i slope %f error %f \n\n", type.Data(), i, sipmGain[i], sipmGainError[i]);
    }
    else
    { // no points pass, fall back to first peak
      printf("!!!!!! no peaks pass cuts for %s hist %i, use first peak \n", type.Data(), i);
      sipmGain[i] = firstPeak[i];
      sipmGainError[i] = 0;
      sipmNumber[i] = double(i);
      sipmNumberError[i] = 0;
    }
  }

  // make final graph of gains
  absGain = new TGraphErrors(sipmGain.size(), &sipmNumber[0], &sipmGain[0], &sipmNumberError[0], &sipmGainError[0]);
  TString absoluteName;
  absoluteName = Form("gain%s_file%i", type.Data(), fileIndex);
  TString absoluteTitle;
  absoluteTitle = Form("absolute %s gain  %s", type.Data(), tag.Data());
  absGain->SetName(absoluteName);
  absGain->SetTitle(absoluteTitle);
  absGain->GetHistogram()->GetYaxis()->SetTitle(absoluteTitle.Data());
  absGain->GetHistogram()->GetXaxis()->SetTitle("channel");
  absGain->SetTitle(absoluteTitle);
  absGain->SetMarkerStyle(23);
  absGain->SetMarkerColor(kRed);
  absGain->SetMarkerSize(1.3);
  fout->Append(absGain);

  // sipms 0-8 mean
  double meanGain = 0;
  for (unsigned i = 0; i < 9; ++i)
    meanGain += sipmGain[i];

  meanGain /= double(9);

  std::vector<double> relGain;
  std::vector<double> relGainError;

  for (unsigned i = 0; i < 12; ++i)
  {
    relGain.push_back(sipmGain[i] / meanGain);
    relGainError.push_back(sipmGainError[i] / meanGain);
    // printf("chan %i gain %f error %f relative gain %f error %f \n", i, sipmGain[i], sipmGainError[i], relGain[i], relGainError[i]);
  }

  TGraphErrors *gRelGain = new TGraphErrors(relGain.size(), &sipmNumber[0], &relGain[0], &sipmNumberError[0], &relGainError[0]);
  gRelGain->SetName(Form("relativeGain%s_file%i", type.Data(), fileIndex));
  gRelGain->SetTitle(Form("relative %s gain %s", type.Data(), tag.Data()));
  gRelGain->GetHistogram()->GetYaxis()->SetTitle("relative gain");
  gRelGain->GetHistogram()->GetXaxis()->SetTitle("channel");
  gRelGain->SetMarkerStyle(23);
  gRelGain->SetMarkerColor(kRed);
  gRelGain->SetMarkerSize(1.3);
  fout->Append(gRelGain);

  TString canName;
  TString canTitle;
  canName = Form("relativeGain%s-%s", type.Data(), tag.Data());
  canTitle = Form("relative gain  %s ", tag.Data());
  TCanvas *canRelGain = new TCanvas(canName, canTitle);
  gPad->SetGrid();
  gRelGain->Draw("AP");
  cout << " line 567 printing " << canRelGain->GetName() << endl;
  // canRelGain->Print(".pdf");

  canName = Form("Gain%s-%s", type.Data(), tag.Data());
  canTitle = Form(" gain %s  %s ", type.Data(), tag.Data());
  TCanvas *canGain = new TCanvas(canName, canTitle);
  gPad->SetGrid();
  absGain->Draw("AP");
  cout << " line 567 printing " << canGain->GetName() << endl;
  canGain->Print(".pdf");

  // save this file's gains for the gain vs file graphs
  int itype = type.Contains("Sum") ? 0 : 1;
  for (int i = 0; i < NONSUMCHANNELS; ++i)
  {
    histFileNum[itype][i].push_back(double(fileIndex));
    histFileNumError[itype][i].push_back(0);
    histGain[itype][i].push_back(sipmGain[i]);
    histGainError[itype][i].push_back(sipmGainError[i]);
  }

  absGain->Print("all");
  for (unsigned i = 0; i < 12; ++i)
  {
    printf("MESSAGE %s chan %i gain %f error %f absolute gain %f error %f \n", type.Data(), i, sipmGain[i], sipmGainError[i], sipmGain[i], sipmGainError[i]);
  }
}

/* process one file: read histos, fit gains, add graphs to fout */
bool processFile(TString fileName)
{
  fin = new TFile(fileName, "readonly");
  if (fin->IsZombie())
  {
    printf("!!! cannot open file %u %s, skipping \n", fileIndex, fileName.Data());
    delete fin;
    return false;
  }

  peakList.clear();
  sumList.clear();

  tag = TString(fileName(fileName.First("-") + 1, 21));
  cout << " gains from file " << fileIndex << " " << fileName << " with date tag " << tag << endl;

  getHistosFromFile();
  removeNoise();
  printf("line171 have peak gain hists %lu and sum gain hists %lu \n", peakList.size(), sumList.size());
  doGains("Sum");
  doGains("Peak");

  // save this file's sum histos for the by-file overlay canvases
  for (unsigned i = 0; i < sumList.size(); ++i)
  {
    int ichan = getChan(sumList[i]);
    if (ichan < 0 || ichan >= NONSUMCHANNELS)
      continue;
    sumHistByFile[ichan].push_back(sumList[i]);
    sumHistFileNum[ichan].push_back(fileIndex);
  }

  fin->Close();
  delete fin;
  return true;
}

/* graphs of gain vs file number for each channel, with canvases */
void makeGainVsFileGraphs()
{
  const char *typeName[2] = {"Sum", "Peak"};
  for (int itype = 0; itype < 2; ++itype)
  {
    // summary canvas with all channels
    TCanvas *canAll = new TCanvas(Form("Gain%sVsFileAllChan", typeName[itype]), Form("%s gain vs file all channels", typeName[itype]), 1200, 900);
    canAll->Divide(4, 4);
    for (int ichan = 0; ichan < NONSUMCHANNELS; ++ichan)
    {
      unsigned n = histGain[itype][ichan].size();
      if (n == 0)
        continue;
      TGraphErrors *g = new TGraphErrors(n, &histFileNum[itype][ichan][0], &histGain[itype][ichan][0],
                                         &histFileNumError[itype][ichan][0], &histGainError[itype][ichan][0]);
      g->SetName(Form("gain%sVsFileChan%i", typeName[itype], ichan));
      g->SetTitle(Form("%s gain chan %i;file number;%s gain", typeName[itype], ichan, typeName[itype]));
      g->SetMarkerStyle(20);
      g->SetMarkerSize(0.8);
      g->SetMarkerColor(kBlue);
      fout->Append(g);

      TCanvas *can = new TCanvas(Form("canGain%sVsFileChan%i", typeName[itype], ichan), Form("%s gain vs file chan %i", typeName[itype], ichan));
      gPad->SetGrid();
      g->Draw("APE1");
      fout->Add(can);

      canAll->cd(ichan + 1);
      gPad->SetGrid();
      g->Draw("APE1");
    }
    canAll->Print(".pdf");
    fout->Add(canAll);
  }

  // single canvas: Sum gain vs file number, all channels overlaid.
  // channels have very different gains (9-11 ~36k, 0-8 ~7k, 12 <1k), so use one pad
  // per group, each with its own y scale, so every channel is visible
  const int chanColors[NONSUMCHANNELS] = {kBlack, kRed, kGreen + 2, kBlue, kMagenta, kCyan + 1, kOrange + 7,
                                          kViolet + 1, kSpring + 5, kRed, kBlue, kGreen + 2, kBlack};
  const int markers[4] = {20, 21, 22, 23};
  const int nGroups = 3;
  const int groupFirst[nGroups] = {9, 0, 12};
  const int groupLast[nGroups] = {11, 8, 12};
  const char *groupName[nGroups] = {"chan 9-11", "chan 0-8", "chan 12"};
  TCanvas *canOverlay = new TCanvas("GainSumVsFileOverlay", "Sum gain vs file all channels overlaid", 1200, 1200);
  canOverlay->Divide(1, nGroups);
  for (int igroup = 0; igroup < nGroups; ++igroup)
  {
    TMultiGraph *mg = new TMultiGraph(Form("gainSumVsFileOverlayGroup%i", igroup),
                                      Form("Sum gain vs file %s;file number;Sum gain", groupName[igroup]));
    TLegend *leg = new TLegend(0.905, 0.1, 0.995, 0.9);
    leg->SetTextSize(0.06);
    for (int ichan = groupFirst[igroup]; ichan <= groupLast[igroup]; ++ichan)
    {
      unsigned n = histGain[0][ichan].size();
      if (n == 0)
        continue;
      TGraphErrors *g = new TGraphErrors(n, &histFileNum[0][ichan][0], &histGain[0][ichan][0],
                                         &histFileNumError[0][ichan][0], &histGainError[0][ichan][0]);
      g->SetName(Form("gainSumVsFileOverlayChan%i", ichan));
      g->SetMarkerStyle(markers[ichan % 4]);
      g->SetMarkerSize(1.0);
      g->SetMarkerColor(chanColors[ichan]);
      g->SetLineColor(chanColors[ichan]);
      mg->Add(g, "PL");
      leg->AddEntry(g, Form("chan %i", ichan), "lp");
    }
    canOverlay->cd(igroup + 1);
    gPad->SetRightMargin(0.1);
    gPad->SetGrid();
    mg->Draw("A");
    leg->Draw();
  }
  canOverlay->Print(".pdf");
  fout->Add(canOverlay);
}

/* for each channel, overlay the QSum gain histograms from each file, normalized, colored by file number */
void makeGainSumByFileCanvases()
{
  gStyle->SetPalette(kRainBow);
  TCanvas *canAll = new TCanvas("GainSumByFileAllChan", "QSum gain histos by file all channels", 1200, 900);
  canAll->Divide(4, 4);
  for (int ichan = 0; ichan < NONSUMCHANNELS; ++ichan)
  {
    unsigned n = sumHistByFile[ichan].size();
    if (n == 0)
      continue;
    TCanvas *can = new TCanvas(Form("canGainSumByFileChan%i", ichan), Form("QSum gain by file chan %i", ichan));
    TLegend *leg = new TLegend(0.75, 0.45, 0.9, 0.9);
    leg->SetTextSize(0.03);
    std::vector<TH1D *> hNorm;
    double ymax = 0;
    // x range: about 5 PE using the largest fitted sum gain for this channel
    double gmax = 0;
    for (unsigned j = 0; j < histGain[0][ichan].size(); ++j)
      gmax = std::max(gmax, histGain[0][ichan][j]);
    for (unsigned j = 0; j < n; ++j)
    {
      TH1D *h = (TH1D *)sumHistByFile[ichan][j]->Clone(Form("QSumChan%i_norm_file%i", ichan, sumHistFileNum[ichan][j]));
      h->SetDirectory(nullptr);
      if (h->Integral() > 0)
        h->Scale(1. / h->Integral());
      h->SetTitle(Form("QSum chan %i by file;ADC;fraction", ichan));
      h->SetLineWidth(1);
      h->SetStats(0);
      if (gmax > 0)
        h->GetXaxis()->SetRangeUser(0, 5.5 * gmax);
      ymax = std::max(ymax, h->GetMaximum());
      hNorm.push_back(h);
      leg->AddEntry(h, Form("file %i", sumHistFileNum[ichan][j]), "l");
    }
    for (unsigned j = 0; j < n; ++j)
    {
      hNorm[j]->SetMaximum(2. * ymax);
      hNorm[j]->Draw(j == 0 ? "HIST PLC" : "HIST PLC SAME");
    }
    gPad->SetLogy();
    gPad->SetGrid();
    leg->Draw();
    can->Print(".pdf");
    fout->Add(can);

    canAll->cd(ichan + 1);
    gPad->SetLogy();
    gPad->SetGrid();
    for (unsigned j = 0; j < n; ++j)
      hNorm[j]->Draw(j == 0 ? "HIST PLC" : "HIST PLC SAME");
  }
  canAll->Print(".pdf");
  fout->Add(canAll);
}

/***********************
 * macro main entry
 * fileNum < 0 (default) runs over all files in fileList
 * fileNum >= 0 runs only fileList[fileNum]
 * all output objects are suffixed _file<index in fileList>
 * ******************* */
void gainPost(int fileNum = -1)
{
  vector<TString> fileList;
  fileList.push_back("post-04_16_2026-04_16_2026-10281297.root");
  fileList.push_back("post-04_24_2026-04_24_2026-10341507.root");
  fileList.push_back("post-04_28_2026-04_28_2026-11344902.root");
  fileList.push_back("post-04_30_2026-04_30_2026-6910781.root");
  fileList.push_back("post-05_01_2026-05_01_2026-10587911.root");
  fileList.push_back("post-05_03_2026-05_03_2026-10135057.root");
  fileList.push_back("post-05_05_2026-05_05_2026-12500971.root");
  fileList.push_back("post-05_07_2026-05_07_2026-10063119.root");
  fileList.push_back("post-05_09_2026-05_09_2026-11006186.root");
  fileList.push_back("post-05_11_2026-05_11_2026-12249461.root");
  fileList.push_back("post-05_14_2026-05_14_2026-10233851.root");
  // fileList.push_back("post-05_18_2026-05_18_2026-7107472.root"); 10 random trigger
  fileList.push_back("post-05_26_2026-05_26_2026-8083870.root");
  fileList.push_back("post-06-09-2026-06-09-2026-9598597.root");

  for (unsigned ilist = 0; ilist < fileList.size(); ++ilist)
    printf("file %u %s \n", ilist, fileList[ilist].Data());

  if (fileNum >= int(fileList.size()))
  {
    printf("max file is %lu \n", fileList.size() - 1);
    return;
  }

  sdate = currentDate();
  printf(" making cans on %s \n", sdate.c_str());

  // open output file
  TString outName;
  if (fileNum < 0)
    outName = Form("gains-allFiles-%s.root", sdate.c_str());
  else
    outName = Form("gains-file%i-%s.root", fileNum, sdate.c_str());
  fout = new TFile(outName, "recreate");

  // function to fit line
  TF1 *line = new TF1("myLine", fline, 0, 2.E5, 2);

  // read old gain file for comparison
  TString gainSavedFileName = TString(getenv("BOBJ")) + TString("gainsCurrent.root");
  readGains = NULL;
  readGains = new TReadGains(gainSavedFileName); // use nominals not from file
  printf("read gains from file %s \n", gainSavedFileName.Data());
  if (!readGains)
  {
    printf("no gain file %s so exit \n", gainSavedFileName.Data());
    exit(0);
  }
  TFile *fileSavedGain = new TFile(gainSavedFileName, "readOnly");
  TGraph *savedPeakGain = NULL;
  fileSavedGain->GetObject("gainPeak", savedPeakGain);
  if (savedPeakGain)
  {
    savedPeakGain->SetName("savedPeakGain");
    fout->Append(savedPeakGain);
  }
  TGraph *savedSumGain = NULL;
  fileSavedGain->GetObject("gainSum", savedSumGain);
  if (savedSumGain)
  {
    savedSumGain->SetName("savedSumGain");
    fout->Append(savedSumGain);
  }

  unsigned nDone = 0;
  for (unsigned ilist = 0; ilist < fileList.size(); ++ilist)
  {
    if (fileNum >= 0 && int(ilist) != fileNum)
      continue;
    fileIndex = ilist;
    if (processFile(fileList[ilist]))
      ++nDone;
  }

  makeGainVsFileGraphs();
  makeGainSumByFileCanvases();

  fout->cd();
  fout->ls();
  fout->Write();
  printf(" processed %u files, output written to %s \n", nDone, fout->GetName());
}
