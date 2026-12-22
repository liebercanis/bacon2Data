/*
 * @file collectHistograms.C
 * @brief Collect every levelCurve<level>File<i> histogram for each fileList
 *        entry i and write them into collect.root, in a directory
 *        named ppm_<val>, where <val> = ppmFile[i] with '.' -> 'p' (0.01 -> ppm_0p01).
 * @note The levelCurve histograms are not in the post-*.root files themselves;
 *       postMacroAllFile.C writes them to postMacroAllFile<i>.root, where i is
 *       the fileList index. That is where they are read from.
 *       The same curves are also written to a numpy file (collect.npz) by
 *       collectToNpz.py, which must be in the current directory.
 */
#include "TFile.h"
#include "TKey.h"
#include "TH1.h"
#include "TDirectory.h"
#include "TString.h"
#include "TClass.h"
#include "TROOT.h"
#include "TSystem.h"
#include <vector>

std::vector<TString> fileList;
std::vector<double> ppmFile;
void collectHistograms(TString outName = "collect.root")
{
    fileList.clear();
    ppmFile.clear();

    fileList.push_back("postMacroAllFile0.root");
    fileList.push_back("postMacroAllFile1.root");
    fileList.push_back("postMacroAllFile2.root");
    fileList.push_back("postMacroAllFile3.root");
    fileList.push_back("postMacroAllFile4.root");
    fileList.push_back("postMacroAllFile5.root");
    fileList.push_back("postMacroAllFile6.root");
    fileList.push_back("postMacroAllFile7.root");
    fileList.push_back("postMacroAllFile8.root");
    fileList.push_back("postMacroAllFile9.root");
    fileList.push_back("postMacroAllFile10.root");
    fileList.push_back("postMacroAllFile11.root");
    fileList.push_back("postMacroAllFile12.root");

    ppmFile.push_back(0.0001); // georgia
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

    if (ppmFile.size() != fileList.size())
    {
        printf("collectHistograms: fileList size %lu != ppmFile size %lu\n", fileList.size(), ppmFile.size());
        return;
    }

    TFile *fout = new TFile(outName, "recreate");
    int nTotal = 0;

    for (unsigned i = 0; i < fileList.size(); ++i)
    {
        TString fname = fileList[i];
        TFile *fin = TFile::Open(fname, "readonly");
        if (!fin || fin->IsZombie())
        {
            printf("collectHistograms: cannot open fileList %u %s\n", i, fname.Data());
            continue;
        }

        TString dirName = Form("ppm_%g", ppmFile[i]);
        dirName.ReplaceAll(".", "p"); // 0.01 -> ppm_0p01, same as LAr_fitter_final.py
        // histogram names carry no file number, so two files with the same ppm
        // would need separate directories
        if (fout->GetDirectory(dirName))
            dirName += Form("_file%u", i);
        TDirectory *dir = fout->mkdir(dirName, Form("%.10g", ppmFile[i])); // title = ppm, read by collectToNpz.py

        int nFile = 0;
        TIter next(fin->GetListOfKeys());
        while (TKey *key = (TKey *)next())
        {
            // keep only the highest cycle of each name
            if (fin->GetKey(key->GetName()) != key)
                continue;
            TString name(key->GetName());
            if (!name.Contains("levelCurve"))
                continue;
            TClass *cl = gROOT->GetClass(key->GetClassName());
            if (!cl || !cl->InheritsFrom("TH1"))
                continue;

            TH1 *h = (TH1 *)key->ReadObj();
            // drop the File<i> suffix (the directory identifies the file) and
            // rename levelCurve0/1/2/3 -> layer_trig/top/middle/bottom
            // (level 0 is the trigger sipms 9,10,11)
            TString newName = name;
            Ssiz_t iFile = newName.Index("File");
            if (iFile != kNPOS)
                newName.Remove(iFile);
            if (newName == "levelCurve0")
                newName = "layer_trig";
            else if (newName == "levelCurve1")
                newName = "layer_top";
            else if (newName == "levelCurve2")
                newName = "layer_middle";
            else if (newName == "levelCurve3")
                newName = "layer_bottom";
            h->SetName(newName);
            dir->cd();
            h->SetDirectory(dir);
            h->Write();
            ++nFile;
        }
        printf("collectHistograms: file %u %s ppm %g -> %s : %i levelCurve histograms\n",
               i, fileList[i].Data(), ppmFile[i], dirName.Data(), nFile);
        nTotal += nFile;
        fin->Close();
        delete fin;
    }

    // fout->Close();
    // delete fout;
    printf("collectHistograms: wrote %i histograms to %s\n", nTotal, outName.Data());

    // fout stays open for browsing, so write its directory structure to disk
    // before python reads the file
    fout->Save();
    fout->Flush();
    TString npzName = outName;
    if (npzName.EndsWith(".root"))
        npzName.Remove(npzName.Length() - 5);
    npzName += ".npz";
    // make the np file with collectToNpz.py, which must be in the current directory
    // the first python3 in PATH may not be able to load ROOT, so find one that can
    TString python;
    for (TString candidate : {"python3", "/usr/local/bin/python3"})
    {
        if (gSystem->Exec(candidate + " -c 'import ROOT, numpy' > /dev/null 2>&1") == 0)
        {
            python = candidate;
            break;
        }
    }
    if (python.IsNull())
    {
        printf("collectHistograms: ERROR no python3 with ROOT and numpy, %s NOT updated\n", npzName.Data());
        return;
    }
    int status = gSystem->Exec(Form("%s collectToNpz.py \"%s\" \"%s\"", python.Data(), outName.Data(), npzName.Data()));
    if (status != 0)
        printf("collectHistograms: ERROR collectToNpz.py failed (status %i), %s NOT updated\n", status, npzName.Data());
}
