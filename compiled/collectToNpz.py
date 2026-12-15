#!/usr/bin/env python3
# Converts collect.root (written by collectHistograms.C) to a numpy .npz file.
# usage: python3 collectToNpz.py [collect.root] [collect.npz]
#
# Arrays in the file (nfile = number of directories, in file order):
#   dirs         (nfile,)        directory name as written by collectHistograms.C
#   ppm          (nfile,)        ppm value (note ppm 1 appears twice)
#   titles       (nfile,)        layer_top histogram title (contains the run tag)
#   bin_centers  (nbins,)        time [ns]
#   bin_edges    (nbins+1,)      time [ns]
#   <hist>       (nfile, nbins)  bin contents, <hist> = layer_top, layer_middle,
#                                layer_bottom, levelCurve4, ...
#   <hist>_err   (nfile, nbins)  bin errors
# Under/overflow bins are not stored. A histogram missing from a directory
# gives a row of NaN. No pickled objects: plain np.load() works.
import os
import sys
import numpy as np
import ROOT


def main(in_name="collect.root", out_name=None):
    if out_name is None:
        out_name = os.path.splitext(in_name)[0] + ".npz"
    if not os.path.exists(in_name):
        sys.exit(f"collectToNpz: no such file {in_name}")
    fin = ROOT.TFile(in_name, "READ")
    if fin.IsZombie():
        sys.exit(f"collectToNpz: cannot open {in_name}")

    keys = [k for k in fin.GetListOfKeys() if k.GetClassName().startswith("TDirectory")]
    dirs = [k.GetName() for k in keys]
    # collectHistograms.C stores the ppm value as the directory title, so the
    # directory names can be anything
    try:
        ppm = [float(k.GetTitle()) for k in keys]
    except ValueError:
        sys.exit(f"collectToNpz: directory titles in {in_name} are not ppm values, rerun collectHistograms.C")
    if not dirs:
        sys.exit(f"collectToNpz: no directories in {in_name}")

    edges = None
    curves = {}
    titles = [""] * len(dirs)
    for i, d in enumerate(dirs):
        tdir = fin.Get(d)
        for name in dict.fromkeys(k.GetName() for k in tdir.GetListOfKeys()):
            h = tdir.Get(name)
            n = h.GetNbinsX()
            ax = h.GetXaxis()
            e = np.array([ax.GetBinLowEdge(b) for b in range(1, n + 2)])
            if edges is None:
                edges = e
            elif not np.array_equal(edges, e):
                sys.exit(f"collectToNpz: {d}/{name} has different binning")
            if name not in curves:
                curves[name] = np.full((len(dirs), n), np.nan)
                curves[name + "_err"] = np.full((len(dirs), n), np.nan)
            curves[name][i] = [h.GetBinContent(b) for b in range(1, n + 1)]
            curves[name + "_err"][i] = [h.GetBinError(b) for b in range(1, n + 1)]
            if name == "layer_top":
                titles[i] = h.GetTitle()
    fin.Close()
    if edges is None:
        sys.exit(f"collectToNpz: no histograms in {in_name}")

    np.savez_compressed(
        out_name,
        dirs=np.array(dirs),
        ppm=np.array(ppm),
        titles=np.array(titles),
        bin_centers=0.5 * (edges[:-1] + edges[1:]),
        bin_edges=edges,
        **curves)
    print(f"collectToNpz: wrote {len(curves) // 2} curves x {len(dirs)} files to {out_name}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
