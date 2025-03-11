## \file
## \ingroup tutorial_pyroot
## \notebook
## Display two histograms and their ratio.
##
## This program illustrates how to plot two histograms and their
## ratio on the same canvas. Original macro by Olivier Couet.
##
## \macro_code
##
## \author Michael Moran

from ROOT import gStyle, gPad, TCanvas, TColor, TGaxis, TH1F, TPad, TLegend, TLine, TFile
from ROOT import kBlack, kRed, kOrange, kPink, kYellow, kGreen, kCyan, kBlue, kViolet, kMagenta, kAzure

color_arr = [kBlack, kRed,kMagenta+2, kOrange, kAzure+1, kBlue, kViolet, kPink+1, kMagenta, kCyan+1, kMagenta,kRed+2,kBlue+2,kOrange-7,kOrange+7,kMagenta-7,kMagenta+7 ]

def read_histo_from_file(file_name, histo_name_patt = 'this_name', * key_words) :
    '''
    Read all histograms (TH1) from a file, and clone them with a new name pattern:

    Parameters:
        file_name:       name of the input file
        histo_name_patt: name pattern to be used to clone/rename the histograms.
                         The string 'this_name' is reserved for the original name of the histogram.
                         By default the original name is used.
        key_words:       a series of key words to be used to clone/rename the histograms, each corresponding to a %s in histo_name_patt.

    Returns:
        hists: a list of all histograms in the file
    '''

    print('Reading ' + file_name)

    hists = []

    f = TFile.Open(file_name, 'READ')

    for key in f.GetListOfKeys() :
        this_name = key.GetName()
        this_obj = f.Get(this_name)
        if not 'TH1' in this_obj.IsA().GetName() : continue

        print(this_name)

        new_name = histo_name_patt.replace('this_name', '%s')
        list_of_keys = (this_name,) + key_words
        h = this_obj.Clone(new_name % tuple(list_of_keys))
        h.SetDirectory(0)

        hists.append(h)

    f.Close()

    return hists


def createH1() :
    h1 = TH1F("h1", ("Two gaussian plots and their ratio; x title; h1 and h2"
                     " histograms"), 100, -5, 5)
    h1.SetLineColor(kBlue+1)
    h1.SetLineWidth(2)
    h1.FillRandom("gaus")
    h1.GetYaxis().SetTitleSize(20)
    h1.GetYaxis().SetTitleFont(43)
    h1.GetYaxis().SetTitleOffset(1.55)
    h1.SetStats(0)
    return h1

def createH2():
    h2 = TH1F("h2", "h2", 100, -5, 5)
    h2.FillRandom("gaus")
    h2.SetLineColor(kRed)
    h2.SetLineWidth(2)
    return h2


def SetStyleH1(h) :
    h.SetLineColor(kBlack)
    h.SetLineWidth(2)
    h.SetMarkerStyle(8)
    h.GetYaxis().SetLabelSize(23)
    h.GetYaxis().SetLabelFont(43)
    h.GetXaxis().SetLabelSize(0)
    h.GetYaxis().SetTitleSize(27)
    h.GetYaxis().SetTitleFont(43)
    h.GetYaxis().SetTitleOffset(1.55)
    h.SetStats(0)
    return h

def SetStyleH2(h) :
    h.SetLineColor(kRed)
    h.SetLineWidth(2)
    h.SetMarkerStyle(8)
    h.SetMarkerColor(kRed)
    return h

def SetStyleHn(h, index = 0, color=None) :
    if index == 0 :
        h.SetLineColor(kBlack)
        h.SetMarkerColor(kBlack)
        h.GetYaxis().SetLabelSize(23)
        h.GetYaxis().SetLabelFont(43)
        h.GetXaxis().SetLabelSize(0)
        h.GetYaxis().SetTitleSize(27)
        h.GetYaxis().SetTitleFont(43)
        h.GetYaxis().SetTitleOffset(1.55)
        h.SetStats(0)
    else :
        if color == None :
            h.SetLineColor(color_arr[index])
            h.SetMarkerColor(color_arr[index])
        else :
            h.SetLineColor(color)
            h.SetMarkerColor(color)
        h.SetLineWidth(2)
        h.SetMarkerStyle(8)
    return h

def SetStyleHnComp(h, index = 0, color=None) :
    if index == 0 :
        h.SetLineColor(kBlack)
        h.SetLineWidth(2)
        h.SetMarkerStyle(8)
        h.GetYaxis().SetLabelSize(27)
        h.GetYaxis().SetLabelFont(43)
        h.GetYaxis().SetTitleSize(31)
        h.GetYaxis().SetTitleFont(43)
        h.GetYaxis().SetTitleOffset(1.2)
        h.GetXaxis().SetLabelSize(25)
        h.GetXaxis().SetLabelFont(43)
        h.GetXaxis().SetLabelOffset(0.01)
        h.GetXaxis().SetTitleSize(31)
        h.GetXaxis().SetTitleFont(43)
        h.GetXaxis().SetTitleOffset(1.15)
        h.SetStats(0)
    else :
        if color == None :
            h.SetLineColor(color_arr[index])
            h.SetMarkerColor(color_arr[index])
        else :
            h.SetLineColor(color)
            h.SetMarkerColor(color)
        h.SetLineWidth(2)
        h.SetMarkerStyle(8)

    return h

def createRatio(h1, h2):
    h3 = h2.Clone("h3")
    #h3.SetLineColor(kBlack)
    h3.SetMarkerStyle(8)
    h3.SetTitle("")
    h3.SetMinimum(0.5)
    h3.SetMaximum(1.5)
    # Set up plot for markers and errors
    h3.Sumw2()
    h3.SetStats(0)
    h3.Divide(h1)

    # get name briefs of h1 and h2 for the y-axis name of ratio
    h1_name_brief = h1.GetTitle().split(";")[0]
    h2_name_brief = h2.GetTitle().split(";")[0]
    # Adjust y-axis settings
    y = h3.GetYaxis()
    y.SetTitle( "ratio to "+h1_name_brief )
    y.SetNdivisions(505)
    y.SetTitleSize(23)
    y.SetTitleFont(43)
    y.SetTitleOffset(1.55)
    y.SetLabelFont(43)
    y.SetLabelSize(23)

    # Adjust x-axis settings
    x = h3.GetXaxis()
    x.SetTitleSize(27)
    x.SetTitleFont(43)
    x.SetTitleOffset(3.5)
    x.SetLabelFont(43)
    x.SetLabelSize(23)

    return h3


def createCanvasPads():
    c = TCanvas("c", "canvas", 800, 800)
    # Upper histogram plot is pad1
    pad1 = TPad("pad1", "pad1", 0, 0.35, 1, 1)
    pad1.SetMargin(0.14, 0.06, 0.02, 0.04)
    pad1.Draw()
    # Lower ratio plot is pad2
    c.cd()  # returns to main canvas before defining pad2
    pad2 = TPad("pad2", "pad2", 0, 0, 1, 0.35)
    pad2.SetMargin(0.14, 0.06, 0.3, 0.0)
    pad2.Draw()

    return c, pad1, pad2

def createLegend(* entries, legend_position = [], draw_options = []) :
    positions = [0.5, 0.90-(len(entries)*0.04), 0.93, 0.90]
    if len(legend_position) == 0 : pass
    elif len(legend_position) == 4 :
        positions = legend_position
    else :
        exit("problematic legend position",legend_position)
    legend = TLegend(positions[0], positions[1], positions[2], positions[3])
    legend.SetLineColor(0)
    itr = 0
    for e in entries :
        e_name_brief = e.GetTitle().split(";")[0]
        # marker option
        marker = "lep"
        # try to figure out legend marker automatically
        if len(draw_options) != 0 :
            do = draw_options[itr]
            if do == "hist" or do == "HIST" :
                if e.GetFillColor() == 0 :
                    marker = "l"
                else :
                    marker = "f"
        if e.IsA().InheritsFrom("TF1") : marker = "l"
        legend.AddEntry(e, e_name_brief, marker)
        itr += 1
    return legend

def createNominalLine(h) :
    l = TLine(h.GetXaxis().GetXmin(), 1., h.GetXaxis().GetXmax(), 1.)
    l.SetLineWidth(2)
    return l

def ratioplot(h1, h2, name):
    # create required parts
    h3 = createRatio(h1, h2)
    l = createLegend(h1, h2)
    c, pad1, pad2 = createCanvasPads()

    # draw everything
    pad1.cd()
    h1.SetTitle("")
    h1.Draw("ep")
    h1.GetYaxis().SetRangeUser(0, h1.GetMaximum()*1.2)
    h2.Draw("ep same")
    l.Draw("same")
    # to avoid clipping the bottom zero, redraw a small axis
    #axis = TGaxis(-5, 20, -5, 220, 20, 220, 510, "")
    #axis.SetLabelFont(43)
    #axis.SetLabelSize(23)
    #axis.Draw()
    pad2.cd()
    h3.Draw("ep")
    line = createNominalLine(h3)
    line.Draw("same")
    h3.Draw("ep same")

    c.SaveAs(name+".pdf")

    # To hold window open when running from command line
    #text = raw_input()

def multi_ratioplot(name, * hists):

    # do not draw the hist title on the top
    gStyle.SetOptTitle(0)

    print(hists[0].GetTitle())

    h_ratio = []
    # create required parts
    for i in range(1, len(hists)) :
        h_ratio.append(createRatio(hists[0], hists[i]))

    l = createLegend(*hists)
    c, pad1, pad2 = createCanvasPads()

    # draw everything
    pad1.cd()
    hists[0].SetTitle("")
    hists[0].Draw("ep")
    hists[0].GetYaxis().SetRangeUser(0, hists[0].GetMaximum()*1.2)

    l.Draw("same")

    for i in range(1, len(hists)) :
        hists[i].Draw("ep same")

    pad2.cd()
    h_ratio[0].Draw("ep")
    line = createNominalLine(h_ratio[0])
    line.Draw("same")

    for h in h_ratio :
        h.Draw("ep same")

    c.SaveAs(name+".pdf")

    return c

    # To hold window open when running from command line
    #text = raw_input()

def comparison_plot(name, * hists, legend_position = [], yrange = [], draw_options = []):

    # do not draw the hist title on the top
    gStyle.SetOptTitle(0)

    #### need to be careful with potential memory leak here when calling this function multiple times: multiple canvases with the same name "c" will be created
    ### could use different names here but will make the memory consumption large when calling this function many times
    ### the best is to delete the created c object right after it was used and not needed anymore, after calling this function
    c = TCanvas("c", "canvas", 800, 600)
    c.SetMargin(0.15, 0.05, 0.16, 0.04)

    # this has to be before setting the hist titles to NULL
    legend = createLegend(*hists, legend_position = legend_position, draw_options = draw_options)

    draw_option = "ep"
    if len(draw_options) :
        if len(hists) != len(draw_options) :
            exit("different number of histos and draw_options")
        else :
            draw_option = draw_options[0]

    if hists[0].IsA().InheritsFrom("TGraph") : draw_option = "AP"
    hists[0].Draw(draw_option)
    hists[0].GetYaxis().SetRangeUser(0, hists[0].GetMaximum()*1.2)
    if len(yrange) != 0 :
        hists[0].GetYaxis().SetRangeUser(yrange[0], yrange[1])

    for i in range(1, len(hists)) :
        draw_option = 'ep'
        if hists[i].IsA().InheritsFrom("TF1") : draw_option = "l"
        if hists[i].IsA().InheritsFrom("TGraph") : draw_option = "P"
        if len(draw_options) :
            draw_option = draw_options[i]
        draw_option += ' same'
        hists[i].Draw(draw_option)

    legend.Draw() # this draws the legend... but the legend will be gone missing after c is passed out of this function scope, unless hists[0].GetListOfFunctions().Add(legend) is called

    c.Update() # force the frame to be drawn

    hists[0].GetListOfFunctions().Add(legend) # weird... but only this can add the legend to the canvas and keep it when c is passed out of this function scope

    c.SaveAs(name+".pdf")

    return c



if __name__ == "__main__":
    h1 = createH1()
    h2 = createH2()
    ratioplot(h1, h2)
