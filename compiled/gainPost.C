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
#include "TReadGains.hxx"

TFile *fin;
TFile *fout;
TString tag;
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
    fout->Append(h);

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
    fSpeNumber.resize(maxPoints);
    fSpeNumberError.resize(maxPoints);
    fFitAdc.resize(maxPoints);
    fFitAdcError.resize(maxPoints);

    printf("MESSAGE for channel %i points %i:\n", i, maxPoints);
    // histogram to fit to from the appropriate list
    TH1D *hFit = peakList[i];
    if (type.Contains("Sum"))
      hFit = sumList[i];
    //

    unsigned nToFit = 0;
    for (int ipeak = 0; ipeak < maxPoints; ++ipeak)
    {
      fSpeNumber[ipeak] = ipeak + 1;
      fSpeNumberError[ipeak] = 0;

      double width = 0;
      if (type.Contains("Sum"))
        width = 400;
      else
        width = 10;
      double fitStart = firstPeak[i] * double(ipeak + 1) - width;
      double fitEnd = firstPeak[i] * double(ipeak + 1) + width;
      double integral0;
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
      fFitAdc[ipeak] = hFit->GetBinLowEdge(ipeakBin);
      fFitAdcError[ipeak] = width / sqrt(integral); // gaussian error sigma/sqrt(N)
      printf("\tPOINT ipeak %i wdith %f integral %f peak %f peakError %f\n", ipeak, width, integral, fFitAdc[ipeak], fFitAdcError[ipeak]);
      // printf("point %i %f %f peak bin %i val %f integral %f \n", ipeak, fitStart, fitEnd, ipeakBin, peakList[i]->GetBinLowEdge(ipeakBin), integral);
    }

    // fit the line

    /* collect list of ipeakBins for integral > something and fill a TGraphErrors
     */
    // printf("THEFIT type %s channel %i fit to %i points \n", type.Data(), i, nToFit);
    TGraphErrors *g = new TGraphErrors(nToFit, &fSpeNumber[0], &fFitAdc[0], &fSpeNumberError[0], &fFitAdcError[0]);
    g->SetName(Form("Graph%sChan%ipoints%i", type.Data(), i, nToFit));
    g->SetTitle(Form("Graph to fit for Chan%i", i));
    // g->Print("all");
    fout->Add(g);

    // fit line
    if (fFitAdc.size() > 1)
    {
      g->Fit("myLine", "Q");
      // g->GetHistogram()->GetListOfFunctions()->ls();
      TF1 *gFit = g->GetFunction("myLine");
      if (gFit != nullptr) // good fit
      {
        TCanvas *gcan = new TCanvas(Form("Gain%sMarkerChan%i", type.Data(), i), Form("%schan%i", type.Data(), i));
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
        fout->Add(g);
        fout->Add(gcan);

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
    else
    { // if only 1 point
      sipmGain[i] = fFitAdc[0];
      sipmGainError[i] = fFitAdcError[0];
      sipmNumber[i] = double(i);
      sipmNumberError[i] = 0;
      printf("\t %s LINEFIT only one point %i slope %f error %f \n\n", type.Data(), i, sipmGain[i], sipmGainError[i]);
    }
  }

  // make final graph of gains
  absGain = new TGraphErrors(sipmGain.size(), &sipmNumber[0], &sipmGain[0], &sipmNumberError[0], &sipmGainError[0]);
  TString absoluteName;
  absoluteName = Form("gain%s", type.Data());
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
  gRelGain->SetName("relativeGain");
  gRelGain->SetTitle("relative Gain");
  gRelGain->GetHistogram()->GetYaxis()->SetTitle("relative gain");
  gRelGain->GetHistogram()->GetXaxis()->SetTitle("channel");
  gRelGain->SetMarkerStyle(23);
  gRelGain->SetMarkerColor(kRed);
  gRelGain->SetMarkerSize(1.3);

  TString canName;
  TString canTitle;
  canName = Form("relativeGain-%s", tag.Data());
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
  fout->Append(absGain);

  absGain->Print("all");
  for (unsigned i = 0; i < 12; ++i)
  {
    printf("MESSAGE %s chan %i gain %f error %f absolute gain %f error %f \n", type.Data(), i, sipmGain[i], sipmGainError[i], sipmGain[i], sipmGainError[i]);
  }
}

/***********************
 * macro main entry
 * ******************* */
void gainPost(int fileNum = 0)
// compiled / post - 04_16_2026 - 04_16_2026 - 10281297.root ") // default all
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

  if (fileNum > fileList.size())
  {
    printf("max file is %lu \n", fileList.size());
    for (unsigned ilist = 0; ilist < fileList.size(); ++ilist)
      printf("file %u %s \n", ilist + 1, fileList[ilist].Data());
    return;
  }

  TString fileName = fileList[fileNum];

  // open file
  fin = new TFile(fileName, "readonly");
  if (fin->IsZombie())
  {
    for (unsigned ilist = 0; ilist < fileList.size(); ++ilist)
      printf("file %u %s \n", ilist + 1, fileList[ilist].Data());
    return;
  }

  sipmGain.resize(13);
  sipmGainError.resize(13);
  sipmNumber.resize(13);
  sipmNumberError.resize(13);

  // put in explicit file name and get tag
  // TString fileName("compiled/post-10_06_2025-10_06_2025-1951999.root");
  tag = TString(fileName(fileName.First("-") + 1, 21));
  cout << " gains from file " << fileName << " with date tag " << tag << endl;

  sdate = currentDate();
  printf(" making cans on %s \n", sdate.c_str());

  // open output file
  std::string sdate = currentDate();
  fout = new TFile(Form("gains-%s-%s.root", tag.Data(), sdate.c_str()), "recreate");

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
    savedPeakGain->SetName("savedSumGain");
    fout->Append(savedSumGain);
  }

  getHistosFromFile();
  removeNoise();
  printf("line171 have peak gain hists %lu and sum gain hists %lu \n", peakList.size(), sumList.size());
  doGains("Sum");
  doGains("Peak");

  fout->ls();
  fout->Write();
}
