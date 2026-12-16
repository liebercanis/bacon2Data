
/*
    pickup graphs from postMacroFile.C
*/
#include "TFile.h"
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TCanvas.h" //
#include "modelAllFit.hh"
TFile *fout;
TString fileName;
TGraph *gr;
TGraph *singletPPM;
TGraph *latePPM;
TGraph *totalPPM;
vector<double> ppmFile;
vector<int> ppmFileNumber;
std::vector<double> singletAve;
std::vector<double> singletRelative;
vector<vector<double>> absorb;
vector<vector<double>> modelSingletVal;
vector<vector<double>> modelLateVal;
vector<vector<double>> modelTotalVal;
vector<vector<double>> peakValLevel;
vector<vector<double>> singletValChannel;
vector<vector<double>> singletValLevel;
vector<vector<double>> lateValChannel;
vector<vector<double>> lateValLevel;
vector<vector<double>> totalValChannel;
vector<vector<double>> totalValLevel;
vector<vector<TH1D *>> hEffNormByFile;   // by [file][channel]
vector<vector<TH1D *>> hEffLevelByFile;  // by [file][level]
vector<vector<double>> singletValByFile; // by [file][channel]
vector<vector<double>> lateValByFile;    // mdodel by dopant and level
vector<vector<TH1D *>> totalModelByFile; // model by dopant and level

void fitBreiWigner(int ichan, TH1D *h, double &normVal, double &normErr, double &meanVal, double &meanErr)
{
    double peakX = h->GetBinCenter(h->GetMaximumBin());
    double peakY = h->GetMaximum();
    double gammaGuess = 20.;
    double normGuess = peakY * TMath::Pi() * gammaGuess / 2.;

    TF1 *fbw = new TF1(Form("fbwChan%i", ichan), "breitwigner", peakX - 100, peakX + 100);
    fbw->SetParNames("norm", "mean", "gamma");
    fbw->SetParameters(normGuess, peakX, gammaGuess);
    h->Fit(fbw, "RQ");
    fbw->SetLineColor(kRed);
    normVal = fbw->GetParameter(0);
    normErr = fbw->GetParError(0);
    meanVal = fbw->GetParameter(1);
    meanErr = fbw->GetParError(1);
}

void makeIntegralGraphs()
{
    fout = new TFile("integralGraphs.root", "recreate");

    int skip = 0;
    ppmFile.push_back(0.001);
    ppmFile.push_back(0.01);
    ppmFile.push_back(0.03);
    ppmFile.push_back(0.05);
    ppmFile.push_back(0.1);
    ppmFile.push_back(0.3);
    ppmFile.push_back(0.5);
    ppmFile.push_back(1.);
    ppmFile.push_back(2.);
    ppmFile.push_back(5.);
    ppmFile.push_back(10.);
    ppmFile.push_back(15.);
    ppmFile.push_back(30.);

    /* need ppm file number */
    for (unsigned ifile = 0; ifile < ppmFile.size(); ++ifile)
        ppmFileNumber.push_back(skip + ifile);

    hEffNormByFile.resize(ppmFile.size());
    hEffLevelByFile.resize(ppmFile.size());
    singletValByFile.resize(ppmFile.size());
    for (int i = 0; i < ppmFile.size(); ++i)
    {
        hEffNormByFile[i].resize(NCHAN);   // number of channels
        hEffLevelByFile[i].resize(NLEVEL); // number of levels
        singletValByFile[i].resize(NCHAN); // number of channels
    }

    // Initialize model parameters and optical properties from modelAllFit.hh
    setupModelAllFit();

    // ppm of file
    absorb.resize(ppmFile.size());
    for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
    {
        {
            for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
            {
                absorb[ifile].push_back(Absorption(ppmFile[ifile], distanceLevel[ilevel]));
                printf("line48  file %i level %i ab %f \n", ifile, ilevel, absorb[ifile].back());
            }
        }
    }

    /*
    for (unsigned ifile = 0; ifile < absorb.size(); ++ifile)
    {
        for (unsigned il = 0; il < absorb[ifile].size(); ++il)
            printf("file %u level %u absorb %E\n", ifile, il, absorb[ifile][il]);
    }
    */

    // for (unsigned ifile = 0; ifile < ppmFile.size(); ++ifile)
    //   tbDraw(-1, ppmFile[ifile]);

    singletValChannel.resize(NCHAN); // number of channels
    lateValChannel.resize(NCHAN);    // number of channels
    totalValChannel.resize(NCHAN);   // number of channels

    singletValLevel.resize(NLEVEL); // number of levels
    lateValLevel.resize(NLEVEL);    // number of levels
    totalValLevel.resize(NLEVEL);   // number of levels
    peakValLevel.resize(NLEVEL);    // number of levels

    /* get data integrals*/
    for (int ifile = 0; ifile < ppmFileNumber.size(); ++ifile)
    {
        fileName.Form("postMacroAllFile%i.root", ppmFileNumber[ifile]);
        cout << " open file  " << fileName.Data() << endl;
        TFile *fin = new TFile(fileName, "readonly");
        TString histName;

        /** loop over channesl to get by integral values */
        for (int ichan = 0; ichan < NCHAN; ++ichan)
        {
            TString histName;
            TH1D *hist = nullptr;
            histName.Form("effNormChan%iFile%i", ichan, ifile);
            fin->GetObject(histName, hist);
            if (!hist)
            {
                printf("cannot get %s from %s \n", histName.Data(), fileName.Data());
                singletValChannel[ichan].push_back(0);
                lateValChannel[ichan].push_back(0);
                totalValChannel[ichan].push_back(0);
                continue;
            }
            // printf("get %s \n", hist->GetName());
            double singletIntegral = hist->Integral(earlyBin, lateBin);
            double lateIntegral = hist->Integral(lateBin, 3000 / 2);
            double totalIntegral = hist->Integral(earlyBin, 15000 / 2);
            singletValChannel[ichan].push_back(singletIntegral);
            lateValChannel[ichan].push_back(lateIntegral);
            totalValChannel[ichan].push_back(totalIntegral);
            singletValByFile[ifile][ichan] = singletIntegral;
            hist->SetDirectory(0); // detach so it survives fin->Close() below
            hEffNormByFile[ifile][ichan] = hist;
        }

        /* loop over levels to get integral values */

        for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
        {
            TString histName;
            TH1D *hist = nullptr;
            histName.Form("levelCurve%iFile%i", ilevel, ifile);
            fin->GetObject(histName, hist);
            if (!hist)
            {
                printf("cannot get %s from %s \n", histName.Data(), fileName.Data());
                singletValLevel[ilevel].push_back(0);
                lateValLevel[ilevel].push_back(0);
                totalValLevel[ilevel].push_back(0);
                peakValLevel[ilevel].push_back(0);
                continue;
            }
            // printf("get %s \n", hist->GetName());
            double singletIntegral = hist->Integral(earlyBin, lateBin);
            double lateIntegral = hist->Integral(lateBin, 3000 / 2);
            double totalIntegral = hist->Integral(earlyBin, 15000 / 2);
            singletValLevel[ilevel].push_back(singletIntegral);
            lateValLevel[ilevel].push_back(lateIntegral);
            totalValLevel[ilevel].push_back(totalIntegral);
            peakValLevel[ilevel].push_back(hist->GetBinContent(hist->GetMaximumBin()));
            hist->SetDirectory(0); // detach so it survives fin->Close() below
            hEffLevelByFile[ifile][ilevel] = hist;
            // printf("line 187 file %i level %i singlet %.3E late %.3E total %.3E peak %.3E \n", ifile, ilevel, singletIntegral, lateIntegral, totalIntegral, hist->GetBinContent(hist->GetMaximumBin()));
            fout->Add(hist);
        }

        fin->Close();
    }
    // for (unsigned ilate = 0; ilate < glate.size(); ++ilate)
    //     printf("%i %s \n", ilate, glate[ilate]->GetName());
    //  fout->ls();

    /* get model integrals*/
    modelSingletVal.resize(NLEVEL); // number of channels
    modelLateVal.resize(NLEVEL);    // number of channels
    modelTotalVal.resize(NLEVEL);   // number of channels
    totalModelByFile.resize(ppmFile.size());
    for (int ifile = 0; ifile < ppmFileNumber.size(); ++ifile)
    {
        fileName.Form("tbModelPPM%i.root", ppmFileNumber[ifile]);
        printf("line 110 open %s \n", fileName.Data());
        TFile *fin = new TFile(fileName, "readonly");
        for (int ichan = 0; ichan < NLEVEL; ++ichan)
        {
            TString histName;
            TH1D *hist = nullptr;
            histName.Form("fitWaveFitLevel%i", ichan);
            fin->GetObject(histName, hist);
            if (!hist)
            {
                printf("cannot get %s from %s \n", histName.Data(), fileName.Data());
                modelSingletVal[ichan].push_back(0);
                modelLateVal[ichan].push_back(0);
                modelTotalVal[ichan].push_back(0);
                continue;
            }
            // TH1D *hcopy = (TH1D *)hist->Clone(Form("fitWaveFitChan%iFile%i", ichan, ifile));
            // hcopy->SetTitle(Form("fitWaveChan%iFile%i %.3fPPM", ichan, ifile, ppmFile[ifile]));
            //  integral is over bins
            // printf("get %s \n", hist->GetName());
            double singletIntegral = hist->Integral(earlyBin, lateBin);
            double lateIntegral = hist->Integral(lateBin, 3000 / 2);
            double totalIntegral = hist->Integral(earlyBin, 15000 / 2);
            modelSingletVal[ichan].push_back(singletIntegral);
            modelLateVal[ichan].push_back(lateIntegral);
            modelTotalVal[ichan].push_back(totalIntegral);
            hist->SetDirectory(0); // detach so it survives fin->Close() below
            fout->Add(hist);
            totalModelByFile[ifile].push_back(hist);
        }
        fin->Close();
    }

    // printf("modelSingletVal size %lu \n", modelSingletVal.size());
    for (int ichan = 0; ichan < modelSingletVal.size(); ++ichan)
    {
        printf("line 233 modelSingletVal ilevel %i size %lu \n", ichan, modelSingletVal[ichan].size());
        for (int ifile = 0; ifile < modelSingletVal[ichan].size(); ++ifile)
        {
            printf("\t line 238 modelSingletVal ilevel %i ifile %i val %f \n", ichan, ifile, modelSingletVal[ichan][ifile]);
        }
    }

    singletAve.resize(4, 0);
    std::vector<int> nlevel;
    nlevel.resize(4, 0);
    for (int ich = 0; ich < singletValByFile[0].size(); ++ich)
    {
        // get level
        if (ich == 0 || ich == 8 || ich > 11)
            continue;
        int ilevel = getLevel(ich);
        if (ilevel > 3)
            continue;
        nlevel[ilevel] += 1;
        if (ilevel == 0)
            singletAve[ilevel] += singletValByFile[0][ich];
        else if (ilevel == 1)
            singletAve[ilevel] += singletValByFile[0][ich];
        else if (ilevel == 2)
            singletAve[ilevel] += singletValByFile[0][ich];
        else if (ilevel == 3)
            singletAve[ilevel] += singletValByFile[0][ich];

        printf("ich %i ilevel %i nlevel %i singlet %.3E \n", ich, ilevel, nlevel[ilevel], singletValByFile[0][ich]);
    }
    for (unsigned ilevel = 0; ilevel < singletAve.size(); ++ilevel)
    {
        singletAve[ilevel] /= double(nlevel[ilevel]);
    }

    singletRelative.resize(NCHAN, 1.);
    for (unsigned ich = 0; ich < NCHAN; ++ich)
    {
        int ilevel = getLevel(ich);
        if (ich == 0 || ich == 8 || ich > 11)
            continue;
        singletRelative[ich] = 1. + (singletValByFile[0][ich] - singletAve[ilevel]) / singletAve[ilevel];
        printf("ich %i ilevel %i nlevel %i singletAve %.3E  val %.3E rel %.3E diff %.3E\n", ich, ilevel, nlevel[ilevel], singletAve[ilevel], singletValByFile[0][ich], singletRelative[ich], 1. + (singletValByFile[0][ich] - singletAve[ilevel]) / singletAve[ilevel]);
    }

    // canvas/draw/print for mgEffLevelWaveVsPPM happens further below, after modelTotalVal
    // has been scaled to the data, so the model overlay can be added to it there.

    // get singlet integrals from model make graphs for each level
    /* setup multigraph singlet*/
    TGraph *singletPPM;
    TMultiGraph *mgSinglet[4]; // one for each level
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        mgSinglet[ilevel] = new TMultiGraph(Form("mgSingletLevel%i", ilevel), Form("Singlet Integrals level %i vs PPM", ilevel));
        mgSinglet[ilevel]->SetName(Form("mgSingletLevel%i", ilevel));
        printf("level %i %s \n", ilevel, mgSinglet[ilevel]->GetName());
    }
    /* setup multigraph late*/
    TGraph *latePPM;
    TMultiGraph *mgLate[4]; // one for each level
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        mgLate[ilevel] = new TMultiGraph(Form("mgLateLevel%i", ilevel), Form("Late Integrals level %i vs PPM", ilevel));
        mgLate[ilevel]->SetName(Form("mgLateLevel%i", ilevel));
        printf("level %i %s \n", ilevel, mgLate[ilevel]->GetName());
    }

    TGraph *totalPPM;
    TMultiGraph *mgTotal[4]; // one for each level
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        mgTotal[ilevel] = new TMultiGraph(Form("mgTotalLevel%i", ilevel), Form("Total Integrals level %i vs PPM", ilevel));
        mgTotal[ilevel]->SetName(Form("mgTotalLevel%i", ilevel));
        printf("level %i %s \n", ilevel, mgTotal[ilevel]->GetName());
    }

    for (int ich = 0; ich < singletValChannel.size(); ++ich)
    {
        if (ich == 0) // channel 0 has no data: skipped when filling singletVal
            continue;
        int ilevel = getLevel(ich);
        if (ilevel > 3)
            continue;
        if (singletValChannel[ich].size() == 0)
            continue;
        printf("level %i %s \n", ilevel, mgSinglet[ilevel]->GetName());
        singletPPM = new TGraph(singletValChannel[ich].size(), &ppmFile[0], &singletValChannel[ich][0]);
        singletPPM->SetName(Form("singletPPMChan%i", ich));
        singletPPM->SetTitle(Form("singletPPMChan%i", ich));
        singletPPM->SetMarkerStyle(21);
        singletPPM->SetMarkerColor(ich + 1);
        singletPPM->SetLineColor(ich + 1);
        if (ich == 9)
            singletPPM->SetMarkerColor(kGreen);
        fout->Add(singletPPM);
        if (ich != 0 && ich != 8)
            mgSinglet[ilevel]->Add(singletPPM, "p");
        TCanvas *csinglet = new TCanvas(Form("canSingletPPMChan%i", ich), "canSingletPPM");
        csinglet->SetName(Form("canSingletPPMChan%i", ich));
        csinglet->SetTitle(Form("canSingletPPMChan%i", ich));
        singletPPM->SetMarkerStyle(21);
        singletPPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        singletPPM->GetHistogram()->GetYaxis()->SetTitle("singlet integral");
        csinglet->SetGrid();
        csinglet->SetLogx();
        singletPPM->Draw("ap");
        csinglet->Print(".pdf");
        fout->Append(csinglet);
    }

    // put everything together
    for (int ich = 0; ich < singletValChannel.size(); ++ich)
    {
        if (ich == 0)
            continue;
        int ilevel = getLevel(ich);
        if (ilevel > 3)
            continue;
        latePPM = new TGraph(lateValChannel[ich].size(), &ppmFile[0], &lateValChannel[ich][0]);
        latePPM->SetName(Form("canLatePPMChan%i", ich));
        latePPM->SetTitle(Form("canLatePPMChan%i", ich));
        latePPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        latePPM->GetHistogram()->GetYaxis()->SetTitle("late integral");
        latePPM->SetMarkerStyle(21);
        latePPM->SetMarkerStyle(21);
        latePPM->SetMarkerColor(ich + 1);
        latePPM->SetLineColor(ich + 1);
        if (ich == 9)
            latePPM->SetMarkerColor(kGreen);
        // printf("line 213 add ich %i level %i %s\n", ich, ilevel, latePPM->GetName());
        fout->Add(latePPM);

        if (ich != 0 && ich != 8)
        {
            mgLate[ilevel]->Add(latePPM, "p");
            // printf("line 220 add ich %i level %i %s\n", ich, ilevel, latePPM->GetName());
        }
        TCanvas *clate = new TCanvas(Form("canlatePPMChan%i", ich), "canlatePPM");
        clate->SetTitle(Form("canLatePPMChan%i", ich));
        latePPM->SetMarkerStyle(21);
        latePPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        latePPM->GetHistogram()->GetYaxis()->SetTitle("late integral");
        clate->SetGrid();
        clate->SetLogx();
        latePPM->Draw("ap");
        clate->Print(".pdf");

        fout->Append(clate);
    }
    /*totals */
    for (int ich = 0; ich < totalValChannel.size(); ++ich)
    {
        if (ich == 0)
            continue;
        int ilevel = getLevel(ich);
        if (ilevel > 3)
            continue;
        totalPPM = new TGraph(totalValChannel[ich].size(), &ppmFile[0], &totalValChannel[ich][0]);
        if (ich != 0 && ich != 8)
        {
            mgTotal[ilevel]->Add(totalPPM, "p");
            // printf("line 220 add ich %i level %i %s\n", ich, ilevel, totalPPM->GetName());
        }
        totalPPM->SetName(Form("canTotalPPMChan%i", ich));
        totalPPM->SetTitle(Form("canTotalPPMChan%i", ich));
        totalPPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        totalPPM->GetHistogram()->GetYaxis()->SetTitle("total integral");
        totalPPM->SetMarkerStyle(21);
        totalPPM->SetMarkerStyle(21);
        totalPPM->SetMarkerColor(ich + 1);
        totalPPM->SetLineColor(ich + 1);
        if (ich == 9)
            totalPPM->SetMarkerColor(kGreen);
        // printf("line 213 add ich %i level %i %s\n", ich, ilevel, totalPPM->GetName());
        TCanvas *cTotal = new TCanvas(Form("canTotalPPMChan%i", ich), "canTotalPPM");
        cTotal->SetTitle(Form("canTotalPPMChan%i", ich));
        totalPPM->SetMarkerStyle(21);
        totalPPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        totalPPM->GetHistogram()->GetYaxis()->SetTitle("total integral");

        totalPPM->Draw("ap");
        cTotal->SetGrid();
        cTotal->SetLogx();
        cTotal->Print(".pdf");
        fout->Add(totalPPM);

        // printf("line 220 add ich %i level %i %s\n", ich, ilevel, totalPPM->GetName());
    }

    /* effNorm integral vs channel number, one curve per file */
    int effNormColors[] = {kRed, kGreen + 2, kBlue, kMagenta, kCyan + 2, kOrange + 7,
                           kSpring, kTeal + 2, kAzure + 2, kViolet, kPink + 9, kBlack};
    TMultiGraph *mgEffNorm = new TMultiGraph("mgEffNormByChannel", "effNorm integral vs channel number");

    for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
    {
        printf("line 569  EffNormByFile for file %i \n", ifile);
        vector<double> chanNum;
        vector<double> chanNumError;
        vector<double> effInt;
        vector<double> effIntError;
        for (int ichan = 0; ichan < hEffNormByFile[ifile].size(); ++ichan)
        {
            if (!hEffNormByFile[ifile][ichan])
                continue;
            if (ichan == 0 || ichan == 8) // skip channels 0, 8
                continue;
            chanNum.push_back(ichan);
            chanNumError.push_back(0);
            double error = 0;
            effInt.push_back(hEffNormByFile[ifile][ichan]->IntegralAndError(0, 7500, error));
            effIntError.push_back(error);
            printf("\t \t line 580 ichan %i effNorm integral %f ± %f \n", ichan, effInt.back(), effIntError.back());
        }
        if (chanNum.size() == 0)
            continue;
        TGraphErrors *gEffNorm = new TGraphErrors(chanNum.size(), &chanNum[0], &effInt[0], &chanNumError[0], &effIntError[0]);

        gEffNorm->SetName(Form("gEffNormByChanFile%i", ifile));
        gEffNorm->SetTitle(Form("%.3f PPM", ppmFile[ifile]));
        gEffNorm->SetMarkerStyle(21);
        gEffNorm->SetMarkerColor(effNormColors[ifile % 12]);
        gEffNorm->SetLineColor(effNormColors[ifile % 12]);
        mgEffNorm->Add(gEffNorm, "lp");
        fout->Add(gEffNorm);
    }
    TCanvas *canEffNormByChan = new TCanvas("canEffNormByChan", "effNorm vs channel");
    canEffNormByChan->SetGrid();
    mgEffNorm->GetXaxis()->SetTitle("channel number");
    mgEffNorm->GetYaxis()->SetTitle("effNorm integral");
    mgEffNorm->Draw("a");
    canEffNormByChan->BuildLegend();
    canEffNormByChan->Print("effNormByChannel.pdf");
    fout->Add(mgEffNorm);
    fout->Append(canEffNormByChan);

    /* singlet integral vs channel number, one curve per file */
    TMultiGraph *mgSingletByFile = new TMultiGraph("mgSingletValByFile", "singlet integral vs channel number");
    for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
    {
        vector<double> chanNum;
        vector<double> singletInt;
        for (int ichan = 1; ichan < singletValByFile[ifile].size(); ++ichan) // channel 0 has no data
        {
            if (ichan == 0 || ichan == 8) // skip channels 0, 8
                continue;
            chanNum.push_back(ichan);
            singletInt.push_back(singletValByFile[ifile][ichan]);
        }
        if (chanNum.size() == 0)
            continue;
        TGraph *gSingletByFile = new TGraph(chanNum.size(), &chanNum[0], &singletInt[0]);
        gSingletByFile->SetName(Form("gSingletValByChanFile%i", ifile));
        gSingletByFile->SetTitle(Form("%.3f PPM", ppmFile[ifile]));
        gSingletByFile->SetMarkerStyle(21);
        gSingletByFile->SetMarkerColor(effNormColors[ifile % 12]);
        gSingletByFile->SetLineColor(effNormColors[ifile % 12]);
        mgSingletByFile->Add(gSingletByFile, "lp");
        fout->Add(gSingletByFile);
    }
    TCanvas *canSingletValByFile = new TCanvas("canSingletValByFile", "singlet integral vs channel");
    canSingletValByFile->SetGrid();
    mgSingletByFile->GetXaxis()->SetTitle("channel number");
    mgSingletByFile->GetYaxis()->SetTitle("singlet integral");
    mgSingletByFile->Draw("a");
    canSingletValByFile->BuildLegend();
    canSingletValByFile->Print("singletValByChannel.pdf");
    fout->Add(mgSingletByFile);
    fout->Append(canSingletValByFile);

    /* hEffNormByFile waveform for each channel, overlaying every file */
    for (int ichan = 0; ichan < NCHAN; ++ichan)
    {
        bool anyData = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
            if (hEffNormByFile[ifile][ichan])
            {
                anyData = true;
                break;
            }
        if (!anyData)
            continue;

        TCanvas *canEffNormWave = new TCanvas(Form("canEffNormWaveChan%i", ichan), Form("effNorm waveform chan %i", ichan));
        canEffNormWave->SetGrid();
        canEffNormWave->SetLogy();
        TLegend *legEffNormWave = new TLegend(0.7, 0.55, 0.9, 0.9);
        bool firstDrawn = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
        {
            if (!hEffNormByFile[ifile][ichan])
                continue;
            TH1D *h = hEffNormByFile[ifile][ichan];
            h->SetLineColor(effNormColors[ifile % 12]);
            h->SetTitle(Form("effNorm chan %i", ichan));
            h->GetXaxis()->SetRangeUser(1000, 7500);
            h->GetXaxis()->SetTitle("time [ns]");
            h->GetYaxis()->SetTitle("effNorm yield");
            legEffNormWave->AddEntry(h, Form("%.3f PPM", ppmFile[ifile]), "l");
            h->Rebin(10);
            h->Draw(firstDrawn ? "hist same" : "hist");
            firstDrawn = true;
        }
        legEffNormWave->Draw();
        canEffNormWave->Print(Form("effNormWaveChan%i.pdf", ichan));
        fout->Append(canEffNormWave);
    }

    /* hEffLevelByFile waveform for each level, overlaying every file */
    for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
    {
        bool anyData = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
            if (hEffLevelByFile[ifile][ilevel])
            {
                anyData = true;
                break;
            }
        if (!anyData)
            continue;

        TCanvas *canEffLevelWave = new TCanvas(Form("canEffLevelWaveLevel%i", ilevel), Form("effLevel waveform level %i", ilevel));
        canEffLevelWave->SetGrid();
        canEffLevelWave->SetLogy();
        TLegend *legEffLevelWave = new TLegend(0.7, 0.55, 0.9, 0.9);
        // curated set of perceptually distinct colors (not a smooth gradient, which
        // clusters adjacent files into near-identical shades in a noisy overlay)
        static const int distinctColors[] = {kBlack, kRed, kBlue, kGreen + 2, kMagenta,
                                             kOrange + 7, kCyan + 2, kViolet, kSpring + 5,
                                             kAzure + 2, kPink + 9, kTeal + 5, kGray + 2};
        bool firstDrawn = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
        {
            if (!hEffLevelByFile[ifile][ilevel])
                continue;
            TH1D *h = hEffLevelByFile[ifile][ilevel];
            h->SetTitle(Form("effLevel level %i", ilevel));
            h->GetXaxis()->SetRangeUser(1000, 7500);
            h->GetXaxis()->SetTitle("time [ns]");
            h->GetYaxis()->SetTitle("effLevel yield");
            int fileColor = distinctColors[ifile % (sizeof(distinctColors) / sizeof(distinctColors[0]))];
            h->SetLineColor(fileColor);
            h->SetMarkerColor(fileColor);
            legEffLevelWave->AddEntry(h, Form("%.3f PPM", ppmFile[ifile]), "l");
            h->Rebin(10);
            h->Draw(firstDrawn ? "hist same" : "hist");
            firstDrawn = true;
        }
        legEffLevelWave->Draw();
        canEffLevelWave->Print(Form("effLevelWaveLevel%i.pdf", ilevel));
        fout->Append(canEffLevelWave);
    }

    /* totalModelByFile waveform for each level, overlaying every file */
    for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
    {
        bool anyModelData = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
            if (ilevel < (int)totalModelByFile[ifile].size() && totalModelByFile[ifile][ilevel])
            {
                anyModelData = true;
                break;
            }
        if (!anyModelData)
            continue;

        TCanvas *canTotalModelByFile = new TCanvas(Form("canTotalModelByFileLevel%i", ilevel), Form("totalModel waveform level %i", ilevel));
        canTotalModelByFile->SetGrid();
        canTotalModelByFile->SetLogy();
        TLegend *legTotalModelByFile = new TLegend(0.7, 0.55, 0.9, 0.9);
        static const int distinctColorsModel[] = {kBlack, kRed, kBlue, kGreen + 2, kMagenta,
                                                  kOrange + 7, kCyan + 2, kViolet, kSpring + 5,
                                                  kAzure + 2, kPink + 9, kTeal + 5, kGray + 2};
        bool firstModelDrawn = false;
        for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
        {
            if (ilevel >= (int)totalModelByFile[ifile].size() || !totalModelByFile[ifile][ilevel])
                continue;
            TH1D *h = totalModelByFile[ifile][ilevel];
            h->SetTitle(Form("totalModel level %i", ilevel));
            h->GetXaxis()->SetRangeUser(1000, 7500);
            h->GetXaxis()->SetTitle("time [ns]");
            h->GetYaxis()->SetTitle("totalModel yield");
            int fileColor = distinctColorsModel[ifile % (sizeof(distinctColorsModel) / sizeof(distinctColorsModel[0]))];
            h->SetLineColor(fileColor);
            h->SetMarkerColor(fileColor);
            legTotalModelByFile->AddEntry(h, Form("%.3f PPM", ppmFile[ifile]), "l");
            h->Draw(firstModelDrawn ? "hist same" : "hist");
            firstModelDrawn = true;
        }
        legTotalModelByFile->Draw();
        canTotalModelByFile->Print(Form("totalModelByFileLevel%i.pdf", ilevel));
        fout->Append(canTotalModelByFile);
    }

    /* hEffNormByFile waveform for each file overlaying every channel
    for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
    {
        TCanvas *canEffNormByFile = new TCanvas(Form("canEffNormByFile%i", ifile), Form("effNorm waveform file %i", ifile));
        canEffNormByFile->SetGrid();
        canEffNormByFile->SetLogy();
        TLegend *legEffNormWave = new TLegend(0.7, 0.55, 0.9, 0.9);
        bool firstDrawn = false;
        for (int ichan = 0; ichan < NCHAN; ++ichan)
        {
            if (!hEffNormByFile[ifile][ichan])
                continue;
            if (ichan == 0 || ichan > 8)
                continue; // channel 0 has no data
            TH1D *h = hEffNormByFile[ifile][ichan];
            h->SetLineColor(effNormColors[ichan % 12]);
            h->SetMarkerColor(effNormColors[ichan % 12]);
            h->SetTitle(Form("effNorm chan %i", ichan));
            h->GetXaxis()->SetRangeUser(1000, 15000);
            h->GetXaxis()->SetTitle("time [ns]");
            h->GetYaxis()->SetTitle("effNorm yield");
            legEffNormWave->AddEntry(h, Form("%.3f PPM", ppmFile[ifile]), "l");
            h->Draw(firstDrawn ? "hist same" : "hist");
            firstDrawn = true;
        }
        // legEffNormWave->Draw();
        canEffNormByFile->BuildLegend();
        canEffNormByFile->Print(Form("effNormByFile%i.pdf", ifile));
        fout->Append(canEffNormByFile);
    }
        */

    printf("MESSAGE singletVal by channel:\n");
    for (int ich = 0; ich < singletValChannel.size(); ++ich)
    {
        for (int ifile = 0; ifile < singletValChannel[ich].size(); ++ifile)
            printf("  chan %i file %i PPM %f singletVal %f\n", ich, ifile, ppmFile[ifile], singletValChannel[ich][ifile]);
    }

    /** *******
     **********************  level canvases *******************
     */
    /*
        make model graphs
    */

    /* scale singlet model graph */
    for (int ilevel = 0; ilevel < modelSingletVal.size(); ++ilevel)
    {
        // printf("line 149 modelSingletVal ilevel %i size %lu \n", ilevel, modelSingletVal[ilevel].size());
        if (modelSingletVal[ilevel].size() == 0)
            continue;
        /* normalize */
        double ratio = singletValLevel[ilevel][0] / modelSingletVal[ilevel][0];
        for (int ifile = 0; ifile < modelSingletVal[ilevel].size(); ++ifile)
        { // loop over files}
            modelSingletVal[ilevel][ifile] = modelSingletVal[ilevel][ifile] * ratio;
            printf("line 215 modelSingletVal ifile %i ppm %.3f modelSingletVal %f  \n", ifile, ppmFile[ifile], modelSingletVal[ilevel][ifile]);
        }
    }
    /* scale total integral has to be compared do model no (1-A) */
    for (int ich = 0; ich < modelTotalVal.size(); ++ich)
    {
        if (ich == 0)
            continue;
        printf("line 149 modelTotalVal ich %i size %lu \n", ich, modelTotalVal[ich].size());
        if (modelTotalVal[ich].size() == 0)
            continue;
        /* normalize */
        double ratio = totalValChannel[ich][0] / modelTotalVal[ich][0];
        for (int ifile = 0; ifile < modelTotalVal[ich].size(); ++ifile)
            modelTotalVal[ich][ifile] = modelTotalVal[ich][ifile] * ratio;
    }

    /* scale late integral has to be compared do model no (1-A) */
    for (int ilevel = 0; ilevel < modelLateVal.size(); ++ilevel)
    {
        printf("line 149 modelLateVal ilevel %i size %lu \n", ilevel, modelLateVal[ilevel].size());
        if (modelLateVal[ilevel].size() == 0)
            continue;
        /* normalize */
        double ratio = lateValLevel[ilevel][0] / modelLateVal[ilevel][0];
        for (int ifile = 0; ifile < modelLateVal[ilevel].size(); ++ifile)
        { // loop over files}
            modelLateVal[ilevel][ifile] = modelLateVal[ilevel][ifile] * ratio;
            // printf("line 151 modelLateVal ifile %i ppm %.3f modelLateVal %f  \n", ifile, ppmFile[ifile], modelLateVal[ilevel][ifile]);
        }
    }
    /* late level canvas */
    for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
    {
        TCanvas *cmg = new TCanvas(Form("canLateMultiLevel%i", ilevel), Form("canLateMultiLevel%i", ilevel));
        cmg->SetGrid();
        cmg->SetLogx();
        mgLate[ilevel]->GetXaxis()->SetTitle("PPM");
        mgLate[ilevel]->GetYaxis()->SetTitle(Form("late integral level %i", ilevel));
        mgLate[ilevel]->Draw("a");
        cmg->BuildLegend();
        cmg->Print(Form("lateMultiLevel%i.pdf", ilevel));
        fout->Add(mgLate[ilevel]);
        fout->Append(cmg);
    }

    /* total level canvas */
    for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
    {
        TCanvas *cmg = new TCanvas(Form("canTotalMultiLevel%i", ilevel), Form("canTotalMultiLevel%i", ilevel));
        cmg->SetGrid();
        cmg->SetLogx();
        mgTotal[ilevel]->GetXaxis()->SetTitle("PPM");
        mgTotal[ilevel]->GetYaxis()->SetTitle(Form("total integral level %i", ilevel));
        mgTotal[ilevel]->Draw("a");
        cmg->BuildLegend();
        cmg->Print(Form("totalMultiLevel%i.pdf", ilevel));
        fout->Add(mgTotal[ilevel]);
        fout->Append(cmg);
    }
    /* singlet level plots */
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        TCanvas *cmg = new TCanvas(Form("canSingletMultiLevel%i", ilevel), Form("canSingletMultiLevel%i", ilevel));
        cmg->SetGrid();
        cmg->SetLogx();
        mgSinglet[ilevel]->GetXaxis()->SetTitle("PPM");
        mgSinglet[ilevel]->GetYaxis()->SetTitle(Form("singlet integral level %i", ilevel));
        mgSinglet[ilevel]->Draw("a");
        cmg->BuildLegend();
        cmg->Print(Form("singletMultiLevel%i.pdf", ilevel));
        fout->Add(mgSinglet[ilevel]);
        fout->Append(cmg);
    }
    /* singlet value vs PPM, all levels overlaid on one canvas (modelSingletVal overlay added below,
       after modelSingletVal has been scaled to the data) */
    TMultiGraph *mgSingletValLevel = new TMultiGraph("mgSingletValLevel", "Singlet value vs PPM, all levels");
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        if (singletValLevel[ilevel].size() == 0)
            continue;
        TGraph *gSingletValLevel = new TGraph(singletValLevel[ilevel].size(), &ppmFile[0], &singletValLevel[ilevel][0]);
        gSingletValLevel->SetName(Form("gSingletValLevel%i", ilevel));
        gSingletValLevel->SetTitle(Form("level %i", ilevel));
        gSingletValLevel->SetMarkerStyle(21);
        gSingletValLevel->SetMarkerColor(ilevel + 1);
        gSingletValLevel->SetLineColor(ilevel + 1);
        fout->Add(gSingletValLevel);
        mgSingletValLevel->Add(gSingletValLevel, "lp");
    }
    /* peak value vs PPM, one canvas per level, plus one combined multigraph of all levels */
    TMultiGraph *mgPeakLevel = new TMultiGraph("mgPeakLevel", "Peak value vs PPM, all levels");
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        if (peakValLevel[ilevel].size() == 0)
            continue;
        TGraph *gPeakPPM = new TGraph(peakValLevel[ilevel].size(), &ppmFile[0], &peakValLevel[ilevel][0]);
        gPeakPPM->SetName(Form("gPeakPPMLevel%i", ilevel));
        gPeakPPM->SetTitle(Form("level %i", ilevel));
        gPeakPPM->SetMarkerStyle(21);
        gPeakPPM->SetMarkerColor(ilevel + 1);
        gPeakPPM->SetLineColor(ilevel + 1);
        fout->Add(gPeakPPM);
        mgPeakLevel->Add(gPeakPPM, "p");

        TCanvas *canPeakPPM = new TCanvas(Form("canPeakPPMLevel%i", ilevel), Form("canPeakPPMLevel%i", ilevel));
        canPeakPPM->SetGrid();
        canPeakPPM->SetLogx();
        gPeakPPM->GetHistogram()->GetXaxis()->SetTitle("PPM");
        gPeakPPM->GetHistogram()->GetYaxis()->SetTitle("peak value");
        gPeakPPM->Draw("ap");
        canPeakPPM->Print(Form("peakPPMLevel%i.pdf", ilevel));
        fout->Append(canPeakPPM);
    }
    TCanvas *canPeakMultiLevel = new TCanvas("canPeakMultiLevel", "canPeakMultiLevel");
    canPeakMultiLevel->SetGrid();
    canPeakMultiLevel->SetLogx();
    mgPeakLevel->GetXaxis()->SetTitle("PPM");
    mgPeakLevel->GetYaxis()->SetTitle("peak value");
    mgPeakLevel->Draw("a");
    canPeakMultiLevel->BuildLegend();
    canPeakMultiLevel->Print("peakMultiLevel.pdf");
    fout->Add(mgPeakLevel);
    fout->Append(canPeakMultiLevel);
    /* effLevelWave integral (totalValLevel) vs PPM, all levels overlaid on one canvas */
    TMultiGraph *mgEffLevelWaveVsPPM = new TMultiGraph("mgEffLevelWaveVsPPM", "effLevelWave integral vs PPM, all levels");
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        if (totalValLevel[ilevel].size() == 0)
            continue;
        TGraph *gEffLevelWaveVsPPM = new TGraph(totalValLevel[ilevel].size(), &ppmFile[0], &totalValLevel[ilevel][0]);
        gEffLevelWaveVsPPM->SetName(Form("gEffLevelWaveVsPPMLevel%i", ilevel));
        gEffLevelWaveVsPPM->SetTitle(Form("level %i", ilevel));
        gEffLevelWaveVsPPM->SetMarkerStyle(21);
        gEffLevelWaveVsPPM->SetMarkerColor(ilevel + 1);
        gEffLevelWaveVsPPM->SetLineColor(ilevel + 1);
        fout->Add(gEffLevelWaveVsPPM);
        mgEffLevelWaveVsPPM->Add(gEffLevelWaveVsPPM, "lp");
    }
    /* calculate relative singletVal for file 0 */
    /* overlay modelTotalVal onto mgEffLevelWaveVsPPM, then draw/print the canvas */
    for (int ilevel = 0; ilevel < NLEVEL; ++ilevel)
    {
        if (modelTotalVal[ilevel].size() == 0)
            continue;
        TGraph *gModelTotalVsPPM = new TGraph(modelTotalVal[ilevel].size(), &ppmFile[0], &modelTotalVal[ilevel][0]);
        gModelTotalVsPPM->SetName(Form("gModelTotalVsPPMLevel%i", ilevel));
        gModelTotalVsPPM->SetTitle(Form("model level %i", ilevel));
        gModelTotalVsPPM->SetLineColor(ilevel + 1);
        gModelTotalVsPPM->SetLineStyle(2);
        gModelTotalVsPPM->SetLineWidth(2);
        fout->Add(gModelTotalVsPPM);
        mgEffLevelWaveVsPPM->Add(gModelTotalVsPPM, "l");
    }
    TCanvas *canEffLevelWaveVsPPM = new TCanvas("canEffLevelWaveVsPPM", "canEffLevelWaveVsPPM");
    canEffLevelWaveVsPPM->SetGrid();
    canEffLevelWaveVsPPM->SetLogx();
    mgEffLevelWaveVsPPM->GetXaxis()->SetTitle("PPM");
    mgEffLevelWaveVsPPM->GetYaxis()->SetTitle("effLevelWave integral");
    mgEffLevelWaveVsPPM->Draw("a");
    canEffLevelWaveVsPPM->BuildLegend();
    canEffLevelWaveVsPPM->Print("effLevelWaveVsPPM.pdf");
    fout->Add(mgEffLevelWaveVsPPM);
    fout->Append(canEffLevelWaveVsPPM);

    /* singlet model graph */
    TGraph *modelSinglet = nullptr;
    int oldLevel = -1;
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        modelSinglet = new TGraph(modelSingletVal[ilevel].size(), &ppmFile[0], &modelSingletVal[ilevel][0]);
        printf("line 134 %i %lu %lu \n", ilevel, modelSingletVal[ilevel].size(), modelSingletVal[ilevel].size());
        modelSinglet->SetName(Form("modelSingletLevel%i", ilevel));
        modelSinglet->SetTitle(Form("modelSingletLevel%i", ilevel));
        modelSinglet->SetLineColor(kBlue);
        modelSinglet->SetLineWidth(2);
        mgSinglet[ilevel]->Add(modelSinglet, "line");
        printf("level %i %s \n", ilevel, modelSinglet->GetName());
        fout->Add(modelSinglet);
    }

    /* scale late model graph */
    oldLevel = -1;
    TGraph *modelLate = nullptr;
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        //  printf("line 134 %i %lu %lu \n", ilevel, singletValChannel[ilevel].size(), modelLateVal[ilevel].size());
        modelLate = new TGraph(modelLateVal[ilevel].size(), &ppmFile[0], &modelLateVal[ilevel][0]);
        modelLate->SetName(Form("modelLateLevel%i", ilevel));
        modelLate->SetTitle(Form("modelLateLevel%i", ilevel));
        modelLate->SetLineColor(kBlue);
        modelLate->SetLineWidth(2);
        if (ilevel == 0 || ilevel == 8)
            continue;
        mgLate[ilevel]->Add(modelLate, "line");
        printf("level %i %s \n", ilevel, modelLate->GetName());
        fout->Add(modelLate);
    }

    oldLevel = -1;
    TGraph *modelTotal = nullptr;
    for (int ilevel = 0; ilevel < 4; ++ilevel)
    {
        //  printf("line 134 %i %lu %lu \n", ilevel, singletValChannel[ilevel].size(), modelLateVal[ilevel].size());
        modelTotal = new TGraph(modelTotalVal[ilevel].size(), &ppmFile[0], &modelTotalVal[ilevel][0]);
        modelTotal->SetName(Form("modelTotalLevel%i", ilevel));
        modelTotal->SetTitle(Form("modelTotalLevel%i", ilevel));
        modelTotal->SetLineColor(kBlue);
        modelTotal->SetLineWidth(2);
        if (ilevel == 0 || ilevel == 8)
            continue;
        mgTotal[ilevel]->Add(modelTotal, "line");
        printf("level %i %s \n", ilevel, modelTotal->GetName());
        fout->Add(modelTotal);
    }

    /* hEffLevelByFile waveform for each file, overlaying every level */
    for (int ifile = 0; ifile < ppmFile.size(); ++ifile)
    {
        TCanvas *canEffLevelByFile = new TCanvas(Form("canEffLevelByFile%i", ifile), Form("effLevel waveform file %i", ifile));
        canEffLevelByFile->SetGrid();
        canEffLevelByFile->SetLogy();
        TLegend *legEffLevelWave = new TLegend(0.7, 0.55, 0.9, 0.9);
        bool firstDrawn = false;
        for (int ilevel = 0; ilevel < 4; ++ilevel)
        {
            if (!hEffLevelByFile[ifile][ilevel])
                continue;
            TH1D *h = hEffLevelByFile[ifile][ilevel];
            h->SetLineColor(effNormColors[ilevel]);
            h->SetMarkerColor(effNormColors[ilevel]);
            h->SetTitle(Form("effLevel file %i", ifile));
            h->GetXaxis()->SetRangeUser(1000, 15000);
            h->GetXaxis()->SetTitle("time [ns]");
            h->GetYaxis()->SetTitle("effLevel yield");
            h->SetLineColor(effNormColors[ilevel]);
            h->SetMarkerColor(effNormColors[ilevel]);
            h->SetLineColor(ilevel);
            h->SetMarkerColor(ilevel);
            legEffLevelWave->AddEntry(h, Form("level %i", ilevel), "l");
            h->Draw(firstDrawn ? "hist same" : "hist");
            firstDrawn = true;
        }
        legEffLevelWave->Draw();
        canEffLevelByFile->Print(Form("effLevelByFile%i.pdf", ifile));
        fout->Append(canEffLevelByFile);
    }
    fout->Write();
    // Disown all objects from fout before Close(): fout->Write() has already
    // persisted everything, and if objects are left in fout's list, Close()
    // will delete them a second time after ROOT's own canvas/object cleanup
    // already did so at macro exit, producing a segfault. Clear() removes the
    // list entries without deleting the objects themselves.
    fout->GetList()->Clear();
    fout->Close();
}