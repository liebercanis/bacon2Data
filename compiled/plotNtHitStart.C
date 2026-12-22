// Loop over the ntHitStart ntuple and plot qpeak, for all hits and by channel (0-12).
//
//   root -l plotQpeak.C+                          all entries
//   root -l 'plotQpeak.C+(1000000)'               first 1M entries
//   root -l 'plotQpeak.C+(-1,"other.root")'       another file
//
// Writes <file name>-qpeak.root and -qpeak.pdf to the current directory.
#include <iostream>
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TMath.h"
#include "TNtuple.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>

std::vector<TH1D *> hLightCurvePass;
std::vector<TH1D *> hLightCurveFail;
std::vector<TH1D *> hEvHitChanPass;
std::vector<TH1D *> hEvHitChanFail;

void plotNtHitStart(Long64_t maxEntries = -1,
                    TString fileName = "/Users/mgold/bacon2Data/compiled/post-04_16_2026-04_16_2026-10281297.root")
{
  double qmin = -10.;
  double qmax = 120.;
  double qsumMax = 200.;

  const int NCHAN = 13;      // channels 0-12
  const int failMask = 0x10; // GAMMA bit in failCodes.hh; event fails if set, other bits are ignored

  TFile *fin = TFile::Open(fileName, "READ");
  if (!fin || fin->IsZombie())
  {
    std::cerr << "cannot open " << fileName << std::endl;
    return;
  }
  TNtuple *nt = nullptr;
  fin->GetObject("ntHitStart", nt); // gets the latest cycle
  if (!nt)
  {
    std::cerr << "no ntHitStart in " << fileName << std::endl;
    return;
  }

  // read only the branches we need
  Float_t chan = 0, qpeak = 0;
  float startTme = 0, qsum = 0;
  float passBit = 0;
  float nev = 0;
  nt->SetBranchStatus("*", 0);
  nt->SetBranchStatus("nev", 1);
  nt->SetBranchAddress("nev", &nev);
  nt->SetBranchStatus("chan", 1); // must enable before setting the address
  nt->SetBranchAddress("chan", &chan);
  nt->SetBranchStatus("qpeak", 1);
  nt->SetBranchAddress("qpeak", &qpeak);
  nt->SetBranchStatus("startTime", 1);
  nt->SetBranchAddress("startTime", &startTme);
  nt->SetBranchStatus("qsum", 1);
  nt->SetBranchAddress("qsum", &qsum);
  nt->SetBranchStatus("passBit", 1);
  nt->SetBranchAddress("passBit", &passBit);

  // output file owns the histograms
  TString tag = gSystem->BaseName(fileName);
  tag.ReplaceAll(".root", "");
  TFile *fout = TFile::Open(tag + "-qpeak.root", "RECREATE");
  if (!fout || fout->IsZombie())
  {
    std::cerr << "cannot write " << tag << "-qpeak.root" << std::endl;
    return;
  }

  // add timing plots
  int MAXSAMPLES = 7500;   // 2 ns per sample, 15 us total
  hLightCurvePass.clear(); // in case the macro is run twice in one session
  hLightCurveFail.clear();
  hEvHitChanPass.clear();
  hEvHitChanFail.clear();
  TDirectory *lightCurvesDir = fout->mkdir("LightCurves");
  lightCurvesDir->cd();
  for (int i = 0; i < NCHAN; ++i)
  {
    // normalized to SPE
    hLightCurvePass.push_back(new TH1D(Form("LightCurveChanPass%i", i), Form("LightCurveChanPass%i", i), MAXSAMPLES, 0, MAXSAMPLES));
    hLightCurvePass.back()->GetXaxis()->SetTitle("time [ns]");
    hLightCurvePass.back()->GetYaxis()->SetTitle("number of photons/2ns");
    // normalized to SPE
    hLightCurveFail.push_back(new TH1D(Form("LightCurveChanFail%i", i), Form("LightCurveChanFail%i", i), MAXSAMPLES, 0, MAXSAMPLES));
    hLightCurveFail.back()->GetXaxis()->SetTitle("time [ns]");
    hLightCurveFail.back()->GetYaxis()->SetTitle("number of photons/2ns");
  }
  // qpeak summed over the hits of one channel in each event
  TDirectory *sumDir = fout->mkdir("sumCurves");
  sumDir->cd();
  for (int i = 0; i < NCHAN; ++i)
  {
    hEvHitChanPass.push_back(new TH1D(Form("evHitChanPass%i", i), Form("event qpeak sum chan %i pass;qpeak sum;events", i), 1000, 0., 120.));
    hEvHitChanFail.push_back(new TH1D(Form("evHitChanFail%i", i), Form("event qpeak sum chan %i fail;qpeak sum;events", i), 1000, 0., 120.));
  }

  fout->cd();
  int nbins = 1000;
  TH1D *hRatio = new TH1D("ratio", "ratio qsum / qpeak;ratio;hits", 1000, 0., 5.);
  // TH2D *hRatioVsTime = new TH2D("ratioVsTime", "ratio vs time;time;ratio", 7500, 0, 7500, 1000, 0., 5.);
  TH2D *hRatioVsTime = new TH2D("ratioVsTime", "ratio qsum/ qpeak vs time;time;ratio", 350, 650, 1000, 1000, 0., 2.);
  TH1D *hPeakAll = new TH1D("qpeakPeakAll", "qpeak all channels;qpeak;hits", 1000, qmin, qmax);
  TH1D *hSumAll = new TH1D("qpeakSum All", "qsum all channels;qsum;hits", 1000, qmin, qsumMax);
  TH2D *hQpeakPassVsTime = new TH2D("qpeakPassVsTime", "qpeak pass vs time;time;qpeak", 1000, 0, 7500, 7500, qmin, qmax);
  TH2D *hQpeakFailVsTime = new TH2D("qpeakFailVsTime", "qpeak fail vs time;time;qpeak", 1000, 0, 7500, 7500, qmin, qmax);
  TH2D *hQpeakVsQSumFail = new TH2D("qpeakVsQSumFail", "qpeak vs qsum fail ;qsum;qpeak", 1000, 0., 25., 1000, 0., 25.);
  TH2D *hQpeakVsQSumPass = new TH2D("qpeakVsQSumPass", "qpeak vs qsum pass;qsum;qpeak", 1000, 0., 25., 1000, 0., 25.);
  TH1D *hChanFail[NCHAN];
  TH1D *hChanPass[NCHAN];
  for (int i = 0; i < NCHAN; ++i)
    hChanFail[i] = new TH1D(Form("qpeakChanFail%i", i), Form("qpeak channel %i fail;qpeak;hits", i), 1000, qmin, qmax);
  for (int i = 0; i < NCHAN; ++i)
    hChanPass[i] = new TH1D(Form("qpeakChanPass%i", i), Form("qpeak channel %i pass;qpeak;hits", i), 1000, qmin, qmax);

  // qpeak summed over all hits in each event; passBit is the same for every hit in an event
  TH1D *hEvNonTrigPass = new TH1D("evQpeakNonTrigPass", "event qpeak sum chan 0-8 pass;qpeak sum;events", 1000, 0., 120.);
  TH1D *hEvNonTrigFail = new TH1D("evQpeakNonTrigFail", "event qpeak sum chan 0-8 fail;qpeak sum;events", 1000, 0., 120.);
  TH1D *hEvTrigPass = new TH1D("evQpeakTrigPass", "event qpeak sum trig chan 9-11 pass;qpeak sum;events", 1000, 0., 120.);
  TH1D *hEvTrigFail = new TH1D("evQpeakTrigFail", "event qpeak sum trig chan 9-11 fail;qpeak sum;events", 1000, 0., 120.);

  // same sums for all events, pass and fail; same binning so they can be superimposed
  TH1D *hQTrigSum = new TH1D("qTrigSum", "event qpeak sum trig chan 9-11;qTrigSum;events", 1000, 0., 120.);
  TH1D *hQNonTrigSum = new TH1D("qNonTrigSum", "event qpeak sum chan 0-8;qNonTrigSum;events", 1000, 0., 120.);
  TH2D *hQTrigVsNonTrig = new TH2D("qTrigSumVsQNonTrigSum", "event qTrigSum vs qNonTrigSum;qNonTrigSum (chan 0-8);qTrigSum (chan 9-11)", 120, 0., 400., 400, 0., 400.);

  float qTrigSum = 0;
  float qNonTrigSum = 0;
  float qChanSum[NCHAN] = {0};
  bool chanHit[NCHAN] = {false};
  bool evPass = false;
  Long64_t nEvents = 0;
  Long64_t nPass = 0;
  // histogram the finished event and reset the sums.
  // Called after GetEntry has already read the first hit of the NEXT event,
  // so it must not use chan/qpeak/passBit -- only the accumulated sums and evPass.
  auto endEvent = [&]()
  {
    hQTrigSum->Fill(qTrigSum);
    hQNonTrigSum->Fill(qNonTrigSum);
    hQTrigVsNonTrig->Fill(qNonTrigSum, qTrigSum);
    if (evPass)
    {
      ++nPass;
      hEvTrigPass->Fill(qTrigSum);
      hEvNonTrigPass->Fill(qNonTrigSum);
    }
    else
    {
      hEvTrigFail->Fill(qTrigSum);
      hEvNonTrigFail->Fill(qNonTrigSum);
    }
    for (int i = 0; i < NCHAN; ++i)
    {
      if (chanHit[i])
        (evPass ? hEvHitChanPass[i] : hEvHitChanFail[i])->Fill(qChanSum[i]);
      qChanSum[i] = 0;
      chanHit[i] = false;
    }
    ++nEvents;
    qTrigSum = 0;
    qNonTrigSum = 0;
  };

  int nevCurrent = -1;
  Long64_t nentries = nt->GetEntries();
  if (maxEntries >= 0 && maxEntries < nentries)
    nentries = maxEntries;
  std::cout << "looping over " << nentries << " of " << nt->GetEntries() << " entries" << std::endl;

  Long64_t badChan = 0;
  int newEvent = -1;

  for (Long64_t entry = 0; entry < nentries; ++entry)
  {
    if (entry > 0 && entry % 20000000 == 0)
      std::cout << "  ... entry " << entry << std::endl;
    if (nt->GetEntry(entry) <= 0)
    {
      std::cerr << "read error at entry " << entry << std::endl;
      break;
    }
    if (nevCurrent != int(nev)) // new event
    {
      if (nevCurrent >= 0) // nothing to fill before the first event
        endEvent();        // fill sums for the event just finished
      nevCurrent = int(nev);
      evPass = !(int(passBit) & failMask);
      // printf("entry %lld event %i \n", entry, nevCurrent);
    }
    // printf("%f %f %f\n", qpeak, qsum, startTme);
    hPeakAll->Fill(qpeak);
    hSumAll->Fill(qsum);
    if (!(int(passBit) & failMask))
    {
      hQpeakPassVsTime->Fill(startTme, qpeak);
      hQpeakVsQSumPass->Fill(qsum, qpeak);
    }
    else
    {
      hQpeakFailVsTime->Fill(startTme, qpeak);
      hQpeakVsQSumFail->Fill(qsum, qpeak);
    }
    hRatio->Fill(qsum / qpeak);
    hRatioVsTime->Fill(startTme, qsum / qpeak);
    // printf("MESSAGE line 1010 entry %lld chan %f qpeak %f startTme %f qsum %f \n", entry, chan, qpeak, startTme, qsum);
    int ic = int(chan);
    if (ic >= 0 && ic <= 8)
      qNonTrigSum += qpeak;
    else if (ic >= 9 && ic <= 11)
      qTrigSum += qpeak;
    if (ic < 0 || ic >= NCHAN)
    {
      ++badChan;
      continue;
    }
    qChanSum[ic] += qpeak;
    chanHit[ic] = true;
    // light curve: startTme is in 2 ns samples; qpeak is already in photons (postAna divides by the gain)
    int istartTme = int(startTme);
    if (istartTme < 0 || istartTme >= MAXSAMPLES)
      istartTme = istartTme < 0 ? -1 : MAXSAMPLES; // under/overflow bin
    if (evPass)
      hLightCurvePass[ic]
          ->SetBinContent(istartTme + 1, hLightCurvePass[ic]->GetBinContent(istartTme + 1) + qpeak);
    else
      hLightCurveFail[ic]
          ->SetBinContent(istartTme + 1, hLightCurveFail[ic]->GetBinContent(istartTme + 1) + qpeak);
    if (evPass)
      hChanPass[ic]->Fill(qpeak);
    else
      hChanFail[ic]->Fill(qpeak);
  }
  if (nevCurrent >= 0)
    endEvent(); // last event
  printf(" %lld events, %lld pass\n", nEvents, nPass);

  printf(" chan        hits        mean         rms   underflow    overflow\n");
  for (int i = 0; i < NCHAN; ++i)
    printf(" %4i %11.0f %11.3f %11.3f %11.0f %11.0f\n", i, hChanFail[i]->GetEntries(), hChanFail[i]->GetMean(),
           hChanFail[i]->GetRMS(), hChanFail[i]->GetBinContent(0), hChanFail[i]->GetBinContent(nbins + 1));
  printf("  all %11.0f %11.3f %11.3f %11.0f %11.0f\n", hPeakAll->GetEntries(), hPeakAll->GetMean(), hPeakAll->GetRMS(),
         hPeakAll->GetBinContent(0), hPeakAll->GetBinContent(nbins + 1));
  if (badChan > 0)
    printf(" %lld hits outside channels 0-%i\n", badChan, NCHAN - 1);

  gStyle->SetOptStat("emr");
  TString pdf = tag + "-qpeak.pdf";

  TCanvas *cAll = new TCanvas("qpeakAllCan", "qpeak all channels", 900, 650);
  cAll->SetLogy();
  hPeakAll->Draw("hist");
  cAll->Print(pdf + "(");

  TCanvas *cSum = new TCanvas("qpeakSumCan", "qpeak sum all channels", 900, 650);
  cSum->SetLogy();
  hSumAll->Draw("hist");
  cSum->Print(pdf);

  TCanvas *cEvSum = new TCanvas("evQpeakSumCan", "event qpeak sums (red = pass)", 1300, 600);
  cEvSum->Divide(2, 1);
  cEvSum->cd(1);
  gPad->SetLogy();
  hEvNonTrigFail->Draw("hist");
  hEvNonTrigPass->SetLineColor(kRed);
  hEvNonTrigPass->Draw("hist same");
  cEvSum->cd(2);
  gPad->SetLogy();
  hEvTrigFail->Draw("hist");
  hEvTrigPass->SetLineColor(kRed);
  hEvTrigPass->Draw("hist same");
  cEvSum->Print(pdf);

  TCanvas *cQSum = new TCanvas("qTrigSumCan", "qTrigSum and qNonTrigSum", 1300, 600);
  cQSum->Divide(2, 1);
  cQSum->cd(1);
  gPad->SetLogy();
  hQNonTrigSum->Draw("hist");
  cQSum->cd(2);
  gPad->SetLogy();
  hQTrigSum->Draw("hist");
  cQSum->Print(pdf);

  // superimposed; draw copies so the styles above are unchanged
  TCanvas *cQSumBoth = new TCanvas("qTrigNonTrigSumCan", "qTrigSum and qNonTrigSum superimposed", 900, 650);
  cQSumBoth->SetLogy();
  TH1 *hNonTrigCopy = hQNonTrigSum->DrawCopy("hist");
  TH1 *hTrigCopy = hQTrigSum->DrawCopy("hist same");
  hNonTrigCopy->SetTitle("event qpeak sums;qpeak sum;events");
  hNonTrigCopy->SetStats(0);
  hNonTrigCopy->SetMaximum(2. * TMath::Max(hNonTrigCopy->GetMaximum(), hTrigCopy->GetMaximum()));
  hNonTrigCopy->SetLineColor(kBlue);
  hTrigCopy->SetStats(0);
  hTrigCopy->SetLineColor(kOrange + 7);
  TLegend *legQSum = new TLegend(0.55, 0.75, 0.88, 0.88);
  legQSum->SetBorderSize(0);
  legQSum->AddEntry(hNonTrigCopy, "qNonTrigSum (chan 0-8)", "l");
  legQSum->AddEntry(hTrigCopy, "qTrigSum (chan 9-11)", "l");
  legQSum->Draw();
  cQSumBoth->Print(pdf);

  // passing events only, superimposed; both have the same binning
  TCanvas *cEvPassBoth = new TCanvas("evQpeakPassCan", "event qpeak sums pass superimposed", 900, 650);
  cEvPassBoth->SetLogy();
  TH1 *hNonTrigPassCopy = hEvNonTrigPass->DrawCopy("hist");
  TH1 *hTrigPassCopy = hEvTrigPass->DrawCopy("hist same");
  hNonTrigPassCopy->SetTitle("event qpeak sums pass;qpeak sum;events");
  hNonTrigPassCopy->SetStats(0);
  hNonTrigPassCopy->SetMaximum(2. * TMath::Max(hNonTrigPassCopy->GetMaximum(), hTrigPassCopy->GetMaximum()));
  hNonTrigPassCopy->SetLineColor(kBlue);
  hTrigPassCopy->SetStats(0);
  hTrigPassCopy->SetLineColor(kOrange + 7);
  TLegend *legEvPass = new TLegend(0.55, 0.75, 0.88, 0.88);
  legEvPass->SetBorderSize(0);
  legEvPass->AddEntry(hNonTrigPassCopy, "non-trigger pass (chan 0-8)", "l");
  legEvPass->AddEntry(hTrigPassCopy, "trigger pass (chan 9-11)", "l");
  legEvPass->Draw();
  cEvPassBoth->Print(pdf);

  // failing events only, superimposed; both have the same binning
  TCanvas *cEvFailBoth = new TCanvas("evQpeakFailCan", "event qpeak sums fail superimposed", 900, 650);
  cEvFailBoth->SetLogy();
  TH1 *hNonTrigFailCopy = hEvNonTrigFail->DrawCopy("hist");
  TH1 *hTrigFailCopy = hEvTrigFail->DrawCopy("hist same");
  hNonTrigFailCopy->SetTitle("event qpeak sums fail;qpeak sum;events");
  hNonTrigFailCopy->SetStats(0);
  hNonTrigFailCopy->SetMaximum(2. * TMath::Max(hNonTrigFailCopy->GetMaximum(), hTrigFailCopy->GetMaximum()));
  hNonTrigFailCopy->SetLineColor(kBlue);
  hTrigFailCopy->SetStats(0);
  hTrigFailCopy->SetLineColor(kOrange + 7);
  TLegend *legEvFail = new TLegend(0.55, 0.75, 0.88, 0.88);
  legEvFail->SetBorderSize(0);
  legEvFail->AddEntry(hNonTrigFailCopy, "non-trigger fail (chan 0-8)", "l");
  legEvFail->AddEntry(hTrigFailCopy, "trigger fail (chan 9-11)", "l");
  legEvFail->Draw();
  cEvFailBoth->Print(pdf);

  TCanvas *cQTrigVsNonTrig = new TCanvas("qTrigVsNonTrigCan", "qTrigSum vs qNonTrigSum", 900, 650);
  cQTrigVsNonTrig->SetLogz();
  cQTrigVsNonTrig->SetRightMargin(0.13); // room for the color scale
  hQTrigVsNonTrig->SetStats(0);
  hQTrigVsNonTrig->Draw("colz");
  cQTrigVsNonTrig->Print(pdf);

  TCanvas *cTimePass = new TCanvas("qpeakPass1VsTimeCan", "qpeak vs time ", 900, 650);
  hQpeakPassVsTime->Draw("colz");
  cTimePass->Print(pdf);

  TCanvas *cTimeFail = new TCanvas("qpeakFail1VsTimeCan", "qpeak vs time ", 900, 650);
  hQpeakFailVsTime->Draw("colz");
  cTimeFail->Print(pdf);

  TCanvas *cQpeakVsQSum = new TCanvas("qpeakVsQSumCanFail", "qpeak vs qsum Fail", 900, 650);
  hQpeakVsQSumFail->Draw("colz");
  cQpeakVsQSum->Print(pdf);

  TCanvas *cQpeakVsQSumPass = new TCanvas("qpeakVsQSumCanPass", "qpeak vs qsum Pass", 900, 650);
  hQpeakVsQSumPass->Draw("colz");
  cQpeakVsQSumPass->Print(pdf);

  TCanvas *cRatio = new TCanvas("ratioCan", "ratio", 900, 650);
  hRatio->Draw("hist");
  cRatio->Print(pdf);

  TCanvas *cRatioVsTime = new TCanvas("ratioVsTimeCan", "ratio vs time", 900, 650);
  hRatioVsTime->Draw("colz");
  cRatioVsTime->Print(pdf);

  TCanvas *cChan = new TCanvas("qpeakByChan", "qpeak by channel", 1500, 1100);
  cChan->Divide(4, 4);
  for (int i = 0; i < NCHAN; ++i)
  {
    cChan->cd(i + 1);
    gPad->SetLogy();
    hChanFail[i]->Draw("hist");
    hChanPass[i]->SetLineColor(kRed);
    hChanPass[i]->Draw("hist same");
  }
  cChan->Print(pdf);

  // light curves by channel: pass (red) superimposed on fail (blue), one canvas per channel
  for (int i = 0; i < NCHAN; ++i)
  {
    TCanvas *cLight = new TCanvas(Form("lightCurveCan%i", i), Form("light curve chan %i (red = pass)", i), 900, 650);
    cLight->SetLogy();
    TH1D *hFail = hLightCurveFail[i];
    TH1D *hPass = hLightCurvePass[i];
    hFail->SetTitle(Form("light curve chan %i;time [samples];number of photons/2ns", i));
    hFail->SetStats(0);
    hFail->SetLineColor(kBlue);
    hPass->SetStats(0);
    hPass->SetLineColor(kRed);
    double ymax = TMath::Max(hFail->GetMaximum(), hPass->GetMaximum());
    hFail->SetMaximum(2. * ymax);
    hFail->SetMinimum(0.5);
    hFail->Draw("hist");
    hPass->Draw("hist same");
    TLegend *legLight = new TLegend(0.65, 0.78, 0.88, 0.88);
    legLight->SetBorderSize(0);
    legLight->AddEntry(hPass, "pass", "l");
    legLight->AddEntry(hFail, "fail", "l");
    legLight->Draw();
    cLight->Print(i == NCHAN - 1 ? pdf + ")" : pdf);
  }

  fout->Write(); // file stays open so the canvases remain drawn
  std::cout << "wrote " << fout->GetName() << " and " << pdf << std::endl;
}
