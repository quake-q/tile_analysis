import sys

import ROOT
from ROOT import gROOT,TF1,kGray,kRed,gPad
import numpy as np

from row import * 
from utils import *
from tid import *
# from lib.ratioplot import * # comparison_plot

### switching to matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy import stats


def plot_row(row_index, date0, date1, side = 0, mod = []) :
    # rdf = read_files([INPUT_PREFIX+"/"+date+".root" for date in DATES])
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
#    rdf_r1_d0 = select_data(rdf, rows = [1], sides = ["A"], remove_bad_status = True)
    # r1_d0 = Row(rdf, 1, mod = 10, do_select_data = True)
    r1_d0 = Row(rdf, row_index, side = side, do_select_data = True)
#    
    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
#    rdf_r1_d1 = select_data(rdf, rows = [1], sides = ["A"], remove_bad_status = True)
    # r1_d1 = Row(rdf, 1, mod = 10, do_select_data = True)
    r1_d1 = Row(rdf, row_index, side = side, do_select_data = True)

    r1_rel = r1_d1.i_rel(r1_d0)
    #r1_rel.plot_mod(10)

    r1_rel.plot(mod = mod)

def compare_ac_for_row(row_index, date0, date1) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1a_d0 = Row(rdf, row_index, side = 0, do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1a_d1 = Row(rdf, row_index, side = 0, do_select_data = True)

    r1a_rel = r1a_d1.i_rel(r1a_d0)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1c_d0 = Row(rdf, row_index, side = 1, do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1c_d1 = Row(rdf, row_index, side = 1, do_select_data = True)

    r1c_rel = r1c_d1.i_rel(r1c_d0)

    r1a_rel.plot_comparison_new(rows_alt = { "side C" : r1c_rel })

def compare_pmt_lr_for_row(row_index, date0, date1) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1l_d0 = Row(rdf, row_index, pmt = 'L', do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1l_d1 = Row(rdf, row_index, pmt = 'L', do_select_data = True)

    r1l_rel = r1l_d1.i_rel(r1l_d0)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1r_d0 = Row(rdf, row_index, pmt = 'R', do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1r_d1 = Row(rdf, row_index, pmt = 'R', do_select_data = True)

    r1r_rel = r1r_d1.i_rel(r1r_d0)

    r1l_rel.plot_comparison_new(rows_alt = { "PMT R" : r1r_rel })


def compare_rows(rows, date0, date1) :
    r0 = 0
    dict_rows = {}
    for r in rows :
        rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
        r1a_d0 = Row(rdf, r, side = 0, do_select_data = True)

        rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
        r1a_d1 = Row(rdf, r, side = 0, do_select_data = True)

        r1a_rel = r1a_d1.i_rel(r1a_d0)

        if r == rows[0] :
            r0 = r1a_rel
        else :
            dict_rows["row"+str(r)] = r1a_rel

    r0.plot_comparison_new(rows_alt = dict_rows)


def plot_rows_avg(rows, date0, date1) :
    rs_d0 = []
    rs_d1 = []
    for r in rows :
        rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
        r1a_d0 = Row(rdf, r, side = 0, do_select_data = True)
        rs_d0.append(r1a_d0)

        rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
        r1a_d1 = Row(rdf, r, side = 0, do_select_data = True)
        rs_d1.append(r1a_d1)

    d0_avg = rs_d0[0].average(rs_d0[1:])
    d1_avg = rs_d1[0].average(rs_d1[1:])

    avg_rel = d1_avg.i_rel(d0_avg)

    avg_rel.plot_comparison()

def slope_summary(r, date0, date1, lb_eb, side = 0) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r_d0 = Row(rdf, r, side = side, do_select_data = True)
    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r_d1 = Row(rdf, r, side = side, do_select_data = True)
    r_rel = r_d1.i_rel(r_d0)

    r_rel.apply_mask()
    p0 = []
    p1 = []
    e0 = []
    e1 = []
    stds = []
    chi2_ndf = []
    for m in range(64) :
        amps, errs = r_rel.get_module(m, lb_eb = lb_eb)
        ## brute force to remove any values < 0.6
        amps[amps < 0.6] = 0.
        std = np.std(amps[amps!=0.])
        errs = amps*0.016 #################!!!!!!!
        h = np_to_histo(amps, errs, r_rel.cell_edges, "htmp"+str(m), "htmp"+str(m))
        f = TF1("ftmp"+str(m), "[0]+[1]*x")
        r = h.Fit(f, option = "E S") # using the default chi2 fit, which exclude empty bins and uses the bin error; E: improved minos error estimate; S: return fit results
        if int(r) == 0 :
            p0.append(r.Parameter(0))
            p1.append(r.Parameter(1))
            e0.append(r.ParError(0))
            e1.append(r.ParError(1))
            stds.append(std)
            chi2_ndf.append(r.Chi2()/r.Ndf())
        else :
            p0.append(0.)
            p1.append(0.)
            e0.append(0.)
            e1.append(0.)
            stds.append(0.)
            chi2_ndf.append(0.)

        comparison_plot("hfit"+str(side)+"_prod"+str(PROD_INDEX_EBC[m+1])+"_mod"+str(m+1), *[h, f])


    print(p0)
    print(p1)
    p0 = np.array(p0)
    p1 = np.array(p1)
    e0 = np.array(e0)
    e1 = np.array(e1)
    stds = np.array(stds)
    chi2_ndf = np.array(chi2_ndf)
    return p0,e0,p1,e1,stds,chi2_ndf


### plot the linear fit parameters p0 and p1 as a function of module number,
### and plot also the chi2/ndf
### plot both A and C sides for comparison. This is not meaningful as A and C sides have different production numbers and hence the distribution of the plastic material is very different
def compare_linear_fit_parameters_ac(r, date0, date1, lb_eb) :
    p0a,e0a,p1a,e1a,stds_a,chi2_ndf_a = slope_summary(r, date0, date1, lb_eb, side = 0)
    p0c,e0c,p1c,e1c,stds_c,chi2_ndf_c = slope_summary(r, date0, date1, lb_eb, side = 1)
    p1a = p1a*100.
    e1a = e1a*100.
    p1c = p1c*100.
    e1c = e1c*100.
    stds_c = -1.*stds_c
    chi2_ndf_a = chi2_ndf_a*0.01
    chi2_ndf_c = chi2_ndf_c*-0.01

    h_stds_a = np_to_histo(chi2_ndf_a, np.zeros(len(stds_a)), hname = "h_stds_a", htitle = "#chi^{2}/ndf x 0.01 A;module no.;p1", plot_index = 0)
    h_stds_c = np_to_histo(chi2_ndf_c, np.zeros(len(stds_c)), hname = "h_stds_c", htitle = "#chi^{2}/ndf x -0.01 C;module no.;p1", plot_index = 0)
    h_stds_a.SetLineColor(kGray)
    h_stds_c.SetLineColor(kRed-9)
    h_stds_a.SetFillColor(kGray)
    h_stds_c.SetFillColor(kRed-9)
    h_p0a = np_to_histo(p0a, e0a, hname = "h_p0a", htitle = "p0 A;module no.;p0", plot_index = 0)
    h_p1a = np_to_histo(p1a, e1a, hname = "h_p1a", htitle = "p1x100 A;module no.;p1", plot_index = 0)
    h_p0c = np_to_histo(p0c, e0c, hname = "h_p0c", htitle = "p0 C;module no.;p0", plot_index = 1)
    h_p1c = np_to_histo(p1c, e1c, hname = "h_p1c", htitle = "p1x100 C;module no.;p1", plot_index = 1)
    c1 = comparison_plot("h_p0", *[h_p0a, h_p0c])
    c1.cd()
    gPad.SetGridx()
    gPad.Update()
    c1.SaveAs("h_p0.pdf")
    c2 = comparison_plot("h_p1", *[h_stds_a, h_stds_c, h_p1a, h_p1c], yrange = [-0.2, 0.2], draw_options = ["hist", "hist", "ep", "ep"])
    c2.cd()
    gPad.SetGridx()
    gPad.SetGridy()
    gPad.Update()
    c2.SaveAs("h_p1.pdf")

# to plot the linear fit parameters for chosen segment: EBA EBC LBA LBC
def linear_fit_parameters(r, date0, date1, seg, sort_by_prod_idx = True) :

    lb_eb = seg[:2]
    side = -1
    if seg[2] == "A" : side = 0
    elif seg[2] == "C" : side = 1
    else :
        print("Can not recognise side",seg[2],"from",seg)
        exit(1)

    p0,e0,p1,e1,stds,chi2_ndf = slope_summary(r, date0, date1, lb_eb, side = side)
    p1 = p1*100.
    e1 = e1*100.
    chi2_ndf = chi2_ndf*0.01

    if sort_by_prod_idx :
        p0 = sort_by_prod_index(p0, seg)
        e0 = sort_by_prod_index(e0, seg)
        p1 = sort_by_prod_index(p1, seg)
        e1 = sort_by_prod_index(e1, seg)
        stds = sort_by_prod_index(stds, seg)
        chi2_ndf = sort_by_prod_index(chi2_ndf, seg)

    h_stds = np_to_histo(chi2_ndf, np.zeros(len(stds)), hname = "h_stds", htitle = "#chi^{2}/ndf x 0.01 C;module no.;p1", plot_index = 0)
    h_stds.SetLineColor(kRed-9)
    h_stds.SetFillColor(kRed-9)
    module_or_production = "production" if sort_by_prod_idx else "module"
    h_p0 = np_to_histo(p0, e0, hname = "h_p0", htitle = "p0 C;"+module_or_production+" no.;p0", plot_index = 1)
    h_p1 = np_to_histo(p1, e1, hname = "h_p1", htitle = "p1x100 C;"+module_or_production+" no.;p1", plot_index = 1)
    c1 = comparison_plot("h_p0", *[h_p0])
    c1.cd()
    gPad.SetGridx()
    gPad.Update()
    c1.SaveAs("h_p0.pdf")
    del c1

    c2 = comparison_plot("h_p1", *[h_stds, h_p1], yrange = [-0.2, 0.2], draw_options = ["hist", "ep"])
    c2.cd()
    gPad.SetGridx()
    gPad.SetGridy()
    gPad.Update()
    c2.SaveAs("h_p1.pdf")
    del c2

## histogram the linear fit parameters.
### will draw two histograms, one for PSM one for BASF
def histogram_linear_fit_parameters(r, date0, date1, seg, sort_by_prod_idx = True) :

    lb_eb = seg[:2]
    side = -1
    if seg[2] == "A" : side = 0
    elif seg[2] == "C" : side = 1
    else :
        print("Can not recognise side",seg[2],"from",seg)
        exit(1)

    p0,e0,p1,e1,stds,chi2_ndf = slope_summary(r, date0, date1, lb_eb, side = side)

    if sort_by_prod_idx :
        p0 = sort_by_prod_index(p0, seg)
        #e0 = sort_by_prod_index(e0, seg)
        p1 = sort_by_prod_index(p1, seg)
        #e1 = sort_by_prod_index(e1, seg)
        #stds = sort_by_prod_index(stds, seg)
        #chi2_ndf = sort_by_prod_index(chi2_ndf, seg)


    print(p0)
    print(p1)

    psm_basf_separation = 37 if side == 1 else 34

    p0_psm  = p0[:psm_basf_separation]
    p0_basf = p0[psm_basf_separation:]
    p1_psm  = p1[:psm_basf_separation]
    p1_basf = p1[psm_basf_separation:]
    # manually remove the empty entries which by default has 0 values
    p0_psm  = p0_psm [p0_psm  != 0.]
    p0_basf = p0_basf[p0_basf != 0.]
    p1_psm  = p1_psm [p1_psm  != 0.]
    p1_basf = p1_basf[p1_basf != 0.]

    #### Welch's t-test (two samples with different variance)
    t_p0, p_p0 = stats.ttest_ind(p0_psm, p0_basf, equal_var=False)
    t_p1, p_p1 = stats.ttest_ind(p1_psm, p1_basf, equal_var=False)

    print(t_p0, p_p0)
    print(t_p1, p_p1)

    p0_range = (0.8, 1.0)
    p1_range = (0. , 1.0e-3)

    nbins = 20

    plt.hist(p0_psm , bins = nbins, range = p0_range, histtype='step', facecolor='g', alpha=0.75, label='PSM' )
    plt.hist(p0_basf, bins = nbins, range = p0_range, histtype='step', facecolor='r', alpha=0.75, label='BASF')

    plt.subplots_adjust(left=0.1, right=0.95, top=0.95, bottom=0.1)

    plt.legend(frameon=False, loc='upper right', fontsize=15)

    plt.xlabel('p0', x=0.95)
    plt.ylabel('Number of modules', y=0.8)

    plt.gca().xaxis.set_major_locator(ticker.MaxNLocator(steps=[5,10]))
    plt.gca().xaxis.set_minor_locator(ticker.AutoMinorLocator())

    plt.text(0.65, 0.8, "t-test p-value: %.1f%%"%(p_p0*100.), fontsize=12, ha='left', va='center', transform=plt.gca().transAxes)

    plt.savefig('p0_hist.pdf')

    plt.show()
    plt.close()

    plt.hist(p1_psm , bins = nbins, range = p1_range, histtype='step', facecolor='g', alpha=0.75, label='PSM' )
    plt.hist(p1_basf, bins = nbins, range = p1_range, histtype='step', facecolor='r', alpha=0.75, label='BASF')

    plt.subplots_adjust(left=0.1, right=0.95, top=0.95, bottom=0.1)

    plt.legend(frameon=False, loc='upper right', fontsize=15)

    plt.xlabel('p1', x=0.95)
    plt.ylabel('Number of modules', y=0.8)

    plt.gca().xaxis.set_major_locator(ticker.MaxNLocator(steps=[5,10]))
    plt.gca().xaxis.set_minor_locator(ticker.AutoMinorLocator())

    plt.text(0.65, 0.8, "t-test p-value: %.1f%%"%(p_p1*100.), fontsize=12, ha='left', va='center', transform=plt.gca().transAxes)

    plt.savefig('p1_hist.pdf')

    plt.show()
    plt.close()



def plot_row_vs_z(row_index, date0, date1, side = 0, mod = []) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(rdf, row_index, side = side, do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(rdf, row_index, side = side, do_select_data = True)

    r1_rel = r1_d1.i_rel(r1_d0)
    #r1_rel.plot_mod(10)

    # for m in range(64) :
    #     r1_rel.plot_comparison(mod = [m], vs_z = True)

    r1_rel.apply_mask()
    r1_rel.plot_comparison_new(vs_z = True)

def plot_row_vs_d(row_index, date0, date1, side = 0, mod = []) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(0, row_index, side = side, do_select_data = True)
    r1_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(0, row_index, side = side, do_select_data = True)
    r1_d1.get_data_from_df(rdf)

    r1_rel = r1_d1.i_rel(r1_d0)

    r1_rel.apply_mask()
    r1_rel.plot_comparison_new(vs_d = True)


def plot_tiles_on_contour(contour_level, date0, date1, side = 0, mod = []) :
    tid = TID()
    tile_mask = tid.find_tiles_along_contour(contour_level) #### max to test 0.2, minimum to test 1e-3
    r0 = 0
    alt_rows = {}
    for row_ind,mask in tile_mask.items() :
        rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
        r_d0 = Row(rdf, row_ind, side = side, do_select_data = True)

        rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
        r_d1 = Row(rdf, row_ind, side = side, do_select_data = True)

        r_rel = r_d1.i_rel(r_d0)
        r_rel.apply_mask(additional_mask = np.array([mask]*64)) ### applying the tile mask here

        if r0 == 0 : r0 = r_rel # assign the first row to r0
        else : # add the rest to a map for alt rows
            alt_rows["Row "+str(row_ind)] = r_rel

    r0.plot_comparison_new(vs_z = True, rows_alt = alt_rows, fixed_row_colour = True)
    r0.plot_comparison_new(vs_d = True, rows_alt = alt_rows, fixed_row_colour = True)


def compare_fit_parameters(row_indices, date0, date1, func, side = 0, init_param = [], func_name = "", sort_by_prod_idx = True, eb_only = True, ymax = [], mask_end_tiles = 0, mask_start_tiles = 0) :
    tiles = TileCollection()

    for row_index in row_indices :
        rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
        r_d0 = Row(rdf, row_index, side = side, do_select_data = True, apply_vel_corr = 5, lb_eb = "EB" if eb_only else "")

        rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
        r_d1 = Row(rdf, row_index, side = side, do_select_data = True, apply_vel_corr = 5, lb_eb = "EB" if eb_only else "")

        r_rel = r_d1.i_rel(r_d0)

        end_tiles_mask = []
        if mask_end_tiles :
            end_tiles_mask = np.ones((64, r_rel.ntiles))
            x = mask_end_tiles
            end_tiles_mask[:, -x:] = 0.
        start_tiles_mask = []
        if mask_start_tiles :
            #### figure out the first tile to mask, need lb_eb
            starting_tile = r_rel.__lb_eb_splitting__
            start_tiles_mask = np.ones((64, r_rel.ntiles))
            x = mask_start_tiles
            start_tiles_mask[:, starting_tile:starting_tile+x] = 0.

        mask = np.multiply(start_tiles_mask, end_tiles_mask)
        r_rel.apply_mask(mask_cell_edges = True, additional_mask = mask)

        r_rel.get_tile_coordinates_and_tids()

        tiles.add_rows([r_rel])

    tiles.compare_fit_parameters(func, vs_d = True, func_name = func_name, sort_by_prod_idx = sort_by_prod_idx, init_param = init_param, ymax = ymax)


def compare_vel_corr(row_index, date0, date1, side = 0, plot_stds = False, plot_stds_all_mod = False) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(0, row_index, side = side, do_select_data = True)
    r1_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(0, row_index, side = side, do_select_data = True)
    r1_d1.get_data_from_df(rdf)

    r1_rel = r1_d1.i_rel(r1_d0)

    r1_rel.apply_mask(mask_cell_edges = True)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r2_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 1)
    r2_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r2_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 1)
    r2_d1.get_data_from_df(rdf)

    r2_rel = r2_d1.i_rel(r2_d0)

    r2_rel.apply_mask(mask_cell_edges = True)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r3_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 2)
    r3_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r3_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 2)
    r3_d1.get_data_from_df(rdf)

    r3_rel = r3_d1.i_rel(r3_d0)

    r3_rel.apply_mask(mask_cell_edges = True)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r4_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 5)
    r4_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r4_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 5)
    r4_d1.get_data_from_df(rdf)

    r4_rel = r4_d1.i_rel(r4_d0)

    r4_rel.apply_mask(mask_cell_edges = True)

    if plot_stds :
        r1_rel.get_stds()
        r2_rel.get_stds()
        r3_rel.get_stds()
        r4_rel.get_stds()
        r1_rel.plot_comparison_new(rows_alt = {"corr type 1": r2_rel, "corr type 2" : r3_rel, "corr type 5" : r4_rel}, plot_stds = True)
        return

    if plot_stds_all_mod : ### taking the std of all 64 modules for each cell
        r1_rel.get_stds()
        r2_rel.get_stds()
        r3_rel.get_stds()
        r4_rel.get_stds()
        r1_masked = np.where(r1_rel.mc_stds != 0, r1_rel.mc_stds, np.nan)
        r2_masked = np.where(r2_rel.mc_stds != 0, r2_rel.mc_stds, np.nan)
        r3_masked = np.where(r3_rel.mc_stds != 0, r3_rel.mc_stds, np.nan)
        r4_masked = np.where(r4_rel.mc_stds != 0, r4_rel.mc_stds, np.nan)
        r1_stds = np.sqrt(np.nanmean(r1_masked**2, axis=0))
        r2_stds = np.sqrt(np.nanmean(r2_masked**2, axis=0))
        r3_stds = np.sqrt(np.nanmean(r3_masked**2, axis=0))
        r4_stds = np.sqrt(np.nanmean(r4_masked**2, axis=0))
        n_cells = len(r1_stds)

        hr1 = np_to_plot(r1_stds, np.zeros(n_cells), name = "hr1", title = "default")
        hr2 = np_to_plot(r2_stds, np.zeros(n_cells), name = "hr2", title = "corr. type 1", plot_index = 1)
        hr3 = np_to_plot(r3_stds, np.zeros(n_cells), name = "hr3", title = "corr. type 2", plot_index = 2)
        hr4 = np_to_plot(r4_stds, np.zeros(n_cells), name = "hr4", title = "corr. type 5", plot_index = 3)

        comparison_plot("h_r%i_%s_stds"%(r1_rel.row_index, "a" if side == 0 else "c"), legend_position = [0.6, 0.3, 0.93, 0.45], *[hr1, hr2, hr3, hr4])
        return

    r1_rel.plot_comparison_new(rows_alt = {"corr type 1": r2_rel, "corr type 2" : r3_rel, "corr type 5" : r4_rel}, vs_z = True)
    r1_rel.plot_comparison_new(rows_alt = {"corr type 1": r2_rel, "corr type 2" : r3_rel, "corr type 5" : r4_rel}, vs_d = True)



def compare_vel_corr5(row_index, date0, date1, side = 0) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(0, row_index, side = side, do_select_data = True)
    r1_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(0, row_index, side = side, do_select_data = True)
    r1_d1.get_data_from_df(rdf)

    r1_rel = r1_d1.i_rel(r1_d0)

    r1_rel.apply_mask(mask_cell_edges = True)

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r4_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 5)
    r4_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r4_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 5)
    r4_d1.get_data_from_df(rdf)

    r4_rel = r4_d1.i_rel(r4_d0)

    r4_rel.apply_mask(mask_cell_edges = True)

    r1_rel.plot_comparison_new(rows_alt = {"corr type 5" : r4_rel}, vs_z = True)
    r1_rel.plot_comparison_new(rows_alt = {"corr type 5" : r4_rel}, vs_d = True)




def compare_vel_corr34(row_index, date0, date1, side = 0) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(0, row_index, side = side, do_select_data = True)
    r1_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(0, row_index, side = side, do_select_data = True)
    r1_d1.get_data_from_df(rdf)

    r1_rel = r1_d1.i_rel(r1_d0)

    r1_rel.apply_mask()

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r2_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 3)
    r2_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r2_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 3)
    r2_d1.get_data_from_df(rdf)

    r2_rel = r2_d1.i_rel(r2_d0)

    r2_rel.apply_mask()

    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r3_d0 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 4)
    r3_d0.get_data_from_df(rdf)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r3_d1 = Row(0, row_index, side = side, do_select_data = True, apply_vel_corr = 4)
    r3_d1.get_data_from_df(rdf)

    r3_rel = r3_d1.i_rel(r3_d0)

    r3_rel.apply_mask()

    r1_rel.plot_comparison_new(rows_alt = {"corr type 3": r2_rel, "corr type 4" : r3_rel}, vs_z = True)
    r1_rel.plot_comparison_new(rows_alt = {"corr type 3": r2_rel, "corr type 4" : r3_rel}, vs_d = True)




def plot_row_pos_periods(row_index, date0, side = 0, plot_pos = True, plot_corr = False, yrange = []) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(rdf, row_index, side = side, do_select_data = True)

    # rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    # r1_d1 = Row(rdf, row_index, side = side, do_select_data = True)

    r1_d0.apply_mask()
    r1_d0.plot_comparison_new(vs_z = True, plot_pos_periods = plot_pos, plot_vel_corr = plot_corr, yrange = yrange)


def print_stds(row_index, date0, date1, side = 0) :
    rdf = read_files([INPUT_PREFIX+"/"+date0+".root"])
    r1_d0 = Row(rdf, row_index, side = side, do_select_data = True)

    rdf = read_files([INPUT_PREFIX+"/"+date1+".root"])
    r1_d1 = Row(rdf, row_index, side = side, do_select_data = True)

    r1_rel = r1_d1.i_rel(r1_d0)

    r1_rel.apply_mask()
    r1_rel.get_stds()

    print(r1_rel.mc_stds)


if __name__ == "__main__":
    """
    code for testing the functions
    """
    if 0 :
        print(local_to_global("B9", 6, 1))

    if 0 :
        segs = ["EBA", "EBC", "LBA", "LBC"]
        # dates = np.array(DATES)[[1,12]]
        for d in DATES : # dates :
            for s in segs :
                c = draw_status_map(d, s)

    if 0 :
        segs = ["EBA"]
        dates = np.array(DATES)[[1,12]]
        for d in dates :
            for s in segs :
                h = get_status_map(d, s)
                print(d,s,get_status_from_map(h, "A13", "EBA02"))
                

    if 0 :
        segs = ["LBA"]
        dates = np.array(DATES)[[1,12]]
        for d in dates :
            for s in segs :
                h = get_status_map(d, s)
                print(h.GetBinContent(3,9))

    # exit()

        
    gROOT.SetBatch(True)

    ROOT.EnableImplicitMT()
    ROOT.EnableThreadSafety()

    ## plot_row(1, DATES[1], DATES[12])  # 2015_12_09 # 2018_12_03
    ## plot_row(4, DATES[1], DATES[12])  # 2015_12_09 # 2018_12_03
    
    # plot_row(1, DATES[0], DATES[13], side = 0)  # 2015_11_11 # 2019_01_19
    # plot_row(4, DATES[0], DATES[13], side = 0)  # 2015_11_11 # 2019_01_19
    # plot_row(1, DATES[0], DATES[13], side = 1)  # 2015_11_11 # 2019_01_19
    # plot_row(4, DATES[0], DATES[13], side = 1)  # 2015_11_11 # 2019_01_19


    # compare_ac_for_row(1, DATES[0], DATES[13])
    # compare_ac_for_row(4, DATES[0], DATES[13])


    # compare_pmt_lr_for_row(1, DATES[0], DATES[13])
    # compare_pmt_lr_for_row(4, DATES[0], DATES[13])

    # compare_rows([1,4], DATES[0], DATES[13])

    # plot_rows_avg([1,2,3], DATES[0], DATES[13])

    # compare_linear_fit_parameters_ac(1, DATES[0], DATES[13], "LB")
    # compare_linear_fit_parameters_ac(4, DATES[0], DATES[13], "EB", sort_by_prod_idx = False) #### this is used to make 2024 June TileCal week (https://indico.cern.ch/event/1421041/) plot on slide 14

    # linear_fit_parameters(4, DATES[0], DATES[13], "EBC")
    # linear_fit_parameters(4, DATES[0], DATES[13], "EBA")
    # linear_fit_parameters(6, DATES[0], DATES[13], "EBA")

    # histogram_linear_fit_parameters(6, DATES[0], DATES[13], "EBA") # this one puts the different p0/p1 parameters for the different rows into a histogram

    
    # plot_row_vs_z(1, DATES[0], DATES[13], side = 0)
    # plot_row_vs_z(1, DATES[0], DATES[13], side = 1)
    # plot_row_vs_z(4, DATES[0], DATES[13], side = 0)
    # plot_row_vs_z(4, DATES[0], DATES[13], side = 1)
    # 
    # plot_row_vs_d(1, DATES[0], DATES[13], side = 0)
    # plot_row_vs_d(1, DATES[0], DATES[13], side = 1)
    # plot_row_vs_d(4, DATES[0], DATES[13], side = 0)
    # plot_row_vs_d(4, DATES[0], DATES[13], side = 1)

    if False :
        rows_a = [ Row(0, 1, side = 0),
                   Row(0, 2, side = 0),
                   Row(0, 3, side = 0),
                   Row(0, 4, side = 0),
                   Row(0, 5, side = 0),
                   Row(0, 6, side = 0),
                   Row(0, 7, side = 0),
                   Row(0, 8, side = 0),
                   Row(0, 9, side = 0),
                  ]
        rows_c = [ Row(0, 1, side = 1),
                   Row(0, 2, side = 1),
                   Row(0, 3, side = 1),
                   Row(0, 4, side = 1),
                   Row(0, 5, side = 1),
                   Row(0, 6, side = 1),
                   Row(0, 7, side = 1),
                   Row(0, 8, side = 1),
                   Row(0, 9, side = 1),
                  ]

        for i in range(9) :
            print("A side, row",i+1,", total ntiles: ",rows_a[i].ntiles,"; LB:",rows_a[i].__lb_eb_splitting__)

        print("")

        for i in range(9) :
            print("C side, row",i+1,", total ntiles: ",rows_c[i].ntiles,"; LB:",rows_c[i].__lb_eb_splitting__)

        pass

    if False :
        tid = TID()
        tid.plot_data()

        tid.interpolate()

        tid.get_interpolator()
        tid.plot_interpolator()
        print(tid.val_interpolator)
        print(tid.err_interpolator)

    if False :
        tid = TID()
        # tid.get_contour(0.2)
        tile_mask = tid.find_tiles_along_contour(contour_level) #### max to test 0.2, minimum to test 1e-3

        """
        tiles0 = TileCollection(date0)
        tiles1 = TileCollection(date1)

        tiles_irel = tiles1.irel(tiles0)
        """

    if False :
        r = Row(0, 1)
        r.get_tile_coordinates_and_tids()
        print(r.tids)
        print(r.tid_errs)

    # plot_tiles_on_contour(0.2, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.1, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.05, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.03, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.01, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.005, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.002, DATES[0], DATES[13], side = 0)
    # plot_tiles_on_contour(0.001, DATES[0], DATES[13], side = 0)

    # level = float(sys.argv[1])
    # plot_tiles_on_contour(level, DATES[0], DATES[13], side = 0)


    # compare_vel_corr34(1, DATES[0], DATES[13], side = 0)
    # compare_vel_corr34(1, DATES[0], DATES[13], side = 1)
    # compare_vel_corr34(2, DATES[0], DATES[13], side = 0)
    # compare_vel_corr34(2, DATES[0], DATES[13], side = 1)
    # compare_vel_corr34(3, DATES[0], DATES[13], side = 0)
    # compare_vel_corr34(3, DATES[0], DATES[13], side = 1)
    # compare_vel_corr34(4, DATES[0], DATES[13], side = 0)
    # compare_vel_corr34(4, DATES[0], DATES[13], side = 1)

    # plot_row_pos_periods(2, DATES[0], side = 1, plot_pos = False, plot_corr = True, yrange = [-2.0, 2.0])

    # print_stds(1, DATES[0], DATES[13], side = 0)

    #compare_vel_corr(1, DATES[0], DATES[13], side = 0, plot_stds = True)
    #compare_vel_corr(1, DATES[0], DATES[13], side = 1, plot_stds = True)
    #compare_vel_corr(4, DATES[0], DATES[13], side = 0, plot_stds = True)
    #compare_vel_corr(4, DATES[0], DATES[13], side = 1, plot_stds = True)

    #compare_vel_corr(1, DATES[0], DATES[13], side = 0, plot_stds_all_mod = True)
    #compare_vel_corr(1, DATES[0], DATES[13], side = 1, plot_stds_all_mod = True)
    #compare_vel_corr(2, DATES[0], DATES[13], side = 0, plot_stds_all_mod = True)
    #compare_vel_corr(2, DATES[0], DATES[13], side = 1, plot_stds_all_mod = True)
    #compare_vel_corr(3, DATES[0], DATES[13], side = 0, plot_stds_all_mod = True)
    #compare_vel_corr(3, DATES[0], DATES[13], side = 1, plot_stds_all_mod = True)
    #compare_vel_corr(4, DATES[0], DATES[13], side = 0, plot_stds_all_mod = True)
    #compare_vel_corr(4, DATES[0], DATES[13], side = 1, plot_stds_all_mod = True)

    #compare_vel_corr5(1, DATES[0], DATES[13], side = 0)
    #compare_vel_corr5(1, DATES[0], DATES[13], side = 1)
    #compare_vel_corr5(2, DATES[0], DATES[13], side = 0)
    #compare_vel_corr5(2, DATES[0], DATES[13], side = 1)
    #compare_vel_corr5(3, DATES[0], DATES[13], side = 0)
    #compare_vel_corr5(3, DATES[0], DATES[13], side = 1)
    #compare_vel_corr5(4, DATES[0], DATES[13], side = 0)
    #compare_vel_corr5(4, DATES[0], DATES[13], side = 1)


    #compare_fit_parameters([1], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([2], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([4], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([5], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #
    #compare_fit_parameters([1], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([2], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([4], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([5], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #
    #
    #compare_fit_parameters([1], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([2], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([4], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([5], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #
    #compare_fit_parameters([1], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([2], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([4], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([5], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)

    #compare_fit_parameters([1,3], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3,6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)

    #compare_fit_parameters([1,3], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3,6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)


    #compare_fit_parameters([1,3], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3,6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)

    #compare_fit_parameters([1,3], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)
    #compare_fit_parameters([3,6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 1, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20)

    compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- x / [1])", init_param = [0.1, 0.1], func_name = "exp", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20, mask_start_tiles = 6)
    compare_fit_parameters([1,6], DATES[0], DATES[13], "[0] * exp(- sqrt(x) / [1])", init_param = [0.1, 0.1], func_name = "sqrt", side = 0, sort_by_prod_idx = True, ymax = [6., 11.], mask_end_tiles = 20, mask_start_tiles = 6)

    # compare_fit_parameters(1, DATES[0], DATES[13], "[0] * exp(- sqrt(x + [2]) / [1])", init_param = [0.1, 0.1, 0.], side = 0, sort_by_prod_idx = False)

