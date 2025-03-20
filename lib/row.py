from tile_collection import *
from utils import * # ROW_CELLS,CELL_TILE_MAPPING,select_data,find_ntiles_in_row,find_ntiles_in_cell_row,special_module_mask,to_real_np,local_to_global
from tile_coordinate import *
from tid import *
from ROOT import TLine,TH1D,TLatex
import numpy as np


def index_to_z(index) :
    return index

class tile(object) :
    def __init__(self, cell, row, index_local, side = 0) :
        """
        index_local: index of the tile within the cell
        index_global: index of the tile, starting from the most central one
        """
        self.index_local = index_local
        self.side = side
        self.index_global = local_to_global(cell, row, self.index_local, self.side)
        self.z = index_to_z(self.index)


class Row(TileCollection) :
    """
    A row object contains one single row, and all 64 modules.
    """
    #### caveats: doesn't handle row 11 and 12!!! because cell D0 cross the pos and neg eta!!! 

    def __init__(self, df, row_index, pmt = "avg", cells = [], side = 0, modules = [], dates = [], apply_vel_corr = 0, do_select_data = True, lb_eb = "") :
        """
        df: ROOT.RDataFrame object. if do_select_data is set to True, selection of the row is applied internally in the constructor
        row_index: row index, 1-11.
        pmt: L, R or avg
        """
        super().__init__() ### this doesn't do anything yet

        self.row_index = row_index
        self.ntiles = find_ntiles_in_row(self.row_index, side)
        self.cells = cells if len(cells) != 0 else ROW_CELLS[self.row_index]
        self.cell_edges = []
        self.__lb_eb_splitting__ = 0
        acc_ind = 0
        for c in self.cells :
            if CELL_TILE_MAPPING[c]["LB_EB"] == 1 and self.__lb_eb_splitting__ == 0 :
                self.__lb_eb_splitting__ = acc_ind
            self.cell_edges.append([acc_ind + 1, c]) ### this is the actual tile number, starting from 1
            acc_ind += find_ntiles_in_cell_row(c, self.row_index, side)
        self.pmt = pmt
        self.side = side
        self.modules = range(64) if len(modules) == 0 else modules #### has to be 0-63. more natural to get the data stored in np array, e.g. self.amplitudes[0] is module_01

        self.lb_eb = lb_eb ### for now this is only needed for the fit. so use the masking function

        self.__apply_mask__ = False
        self.__apply_plot_mask__ = True

        self.__inverted_mask__ = []# this mask is 1 for bad tiles, 0 for good tiles
        self.__mask__ = []# this mask is 0 for bad tiles, 1 for good tiles
        if self.__apply_plot_mask__ or self.__apply_mask__ :
            self.__inverted_mask__ = special_module_mask(self.row_index, self.side)
            self.__mask__ = self.__inverted_mask__
            self.__mask__ = self.__mask__ - 1.
            self.__mask__ = -1. * self.__mask__
            self.__mask__[self.__mask__ == 0.] = 0.

        self.__is_relative__ = False
        self.__verbose__ = False

        self.apply_vel_corr = apply_vel_corr # whether to apply correction on the Cs source velocity

        self.hname = "h_row_" + str(row_index)
        self.ytitle = "I/I_{0}" if self.__is_relative__ else "I"
        if self.side == 0 : self.hname += '_a'
        elif self.side == 1 : self.hname += '_c'
        if self.pmt == 'L' : self.hname += '_pmtL'
        elif self.pmt == 'R' : self.hname += '_pmtR'
        print(self.hname)

        self.df = df
        self.dates = dates
        self.do_select_data = do_select_data

        self.mc_stds = np.array( [ np.zeros(len(self.cells)) ] * 64 ) #### standard deviations of each cellxmodule

        if df != 0 :
            self.get_data_from_df(df)

        # the coordinates of the tiles
        self.r = 0
        self.z_coordinates = []
        self.tile_coordinates = []
        self.tids = []
        self.tid_errs = []

    def get_data_from_df(self, df) :
        self.df = df
        if self.do_select_data :
            self.df = select_data(self.df, rows = [self.row_index], cell_families = self.cells, sides = ['A' if self.side == 0 else 'C'], do_remove_bad_status = True, do_remove_bad_runs = True, cutflow = True) ### by default reading all 64 modules

        # converting df to numpy - tmp, to be deleted eventually
        np_df = self.df.AsNumpy(columns=["PMT", "Module", "Cell", "Amplitudes", "Amplitudes_err", "LsCorr", "tiles_pos_periods"])
        np_mods = np.array( [  int(m.c_str()[3:])-1 for m in np_df["Module"] ] ) # converting Module to int starting from 0
        np_cells = np_df["Cell"]
        np_pmts = np_df["PMT"]
        np_amps = to_real_np(np_df["Amplitudes"])
        np_amp_errs = to_real_np(np_df["Amplitudes_err"])
        np_corrs = np_df["LsCorr"]
        np_pos_periods = to_real_np(np_df["tiles_pos_periods"])

        # apply ls corrections
        np_amps = np.multiply(np_amps.transpose(), np_corrs).transpose()

        # 2D map storing amplitudes for the row x modules
        self.amplitudes = np.array( [ np.zeros(self.ntiles) ]*64 ) # full map initialise to 0
        self.errs = np.array( [ np.zeros(self.ntiles) ]*64 ) # full map initialise to 0

        self.pos_periods = np.array( [ np.zeros(self.ntiles) ]*64 )

        for m in self.modules :
            # find the indices for module m
            IDX_MOD = np.where(np_mods == m)
            for c in self.cells :
                IDX_CELL = np.where(np_cells == c)
                IDX = np.intersect1d(IDX_MOD, IDX_CELL)

                amps = np_amps[IDX]
                amp_errs = np_amp_errs[IDX]
                pos_periods = np_pos_periods[IDX]
                pmts = np_pmts[IDX]

                # skip cell/modules/pmt without data
                if len(amps) == 0 : continue
                if len(amps) != 2 : ### this probably shouldn't happen
                    print("do not contain both L and R PMTs. This is only a check point. If this happens, just skip it and take the only PMT that exists")
                    print(m)
                    print(c)
                    print(IDX_MOD)
                    print(IDX_CELL)
                    print(IDX)
                    print(np_amps[IDX])
                    print(np_pmts[IDX])
                    exit(1)


                ### get only the first ntiles values.
                ### This is needed because the original ROOT file has a fixed length of ~75 no matter the actual number of tiles.
                ### so there will be ntiles real values and the rest are 0.s that are not needed
                ntiles = find_ntiles_in_cell_row(c, self.row_index, self.side)
                amps = amps[:, :ntiles]
                amp_errs = amp_errs[:, :ntiles]

                pos_periods = pos_periods[:, :ntiles]

##                if np.any(amps == 0) or np.any(pos_periods == 0) : #### why some of them are still empty at this poiont?????
##                    print(amps)
##                    print(pos_periods)

                if self.apply_vel_corr == 1 or self.apply_vel_corr == 2 :
                    amps = apply_velocity_correction( amps, pos_periods, self.apply_vel_corr )
                    amp_errs = apply_velocity_correction( amp_errs, pos_periods, self.apply_vel_corr )


                # choose PMT
                if self.pmt == "L" :
                    idx_pmtl = np.where( pmts == CELL_TILE_MAPPING[c]["PMTs"][0] )
                    if len(idx_pmtl) > 1 :
                        exit("More than one entry found for module",m,", cell",c,", pmt L (",CELL_TILE_MAPPING[c]["PMTs"][0],")")
                    amps = amps[idx_pmtl]
                    amp_errs = amp_errs[idx_pmtl]
                elif self.pmt == "R" : 
                    idx_pmtr = np.where( pmts == CELL_TILE_MAPPING[c]["PMTs"][1] )
                    if len(idx_pmtr) > 1 :
                        exit("More than one entry found for module",m,", cell",c,", pmt L (",CELL_TILE_MAPPING[c]["PMTs"][0],")")
                    amps = amps[idx_pmtr]
                    amp_errs = amp_errs[idx_pmtr]

                # get average of the two PMTs. will return the original value if only one PMT exist.
                # after this, amps and amp_errs changes from [[array for pmt1], [array for pmt2]] to [array of L/R or average]
                amps = np.average(amps, axis = 0)
                amp_errs = np.sqrt( np.sum(amp_errs**2, axis = 0) ) / float(len(amp_errs))

                pos_periods = np.average(pos_periods, axis = 0)

                #### overriding the fitted errors from the amplitude method
                amp_errs = amps*0.016 # 1.6% from Adria

                # flip the elements to match the row alignment
                ## this applies to everywhere, except for LBA
                if not (self.side == 0 and CELL_TILE_MAPPING[c]["LB_EB"] == 0) :
                    amps = np.flip(amps)
                    amp_errs = np.flip(amp_errs)

                    pos_periods = np.flip(pos_periods)

                if self.__verbose__ : print(c)

                # fill the amps to the map
                for i in range(ntiles) :
                    self.amplitudes[m][local_to_global(c, self.row_index, i, self.side)] = amps[i]
                    if self.__verbose__ : print(self.amplitudes[m][local_to_global(c, self.row_index, i, self.side)])
                    self.errs[m][local_to_global(c, self.row_index, i, self.side)] = amp_errs[i]

                    self.pos_periods[m][local_to_global(c, self.row_index, i, self.side)] = pos_periods[i]


            ### now end of this module
            ### apply corr type 3 and 4 which are drived based on the entire row
            if self.apply_vel_corr == 3 or self.apply_vel_corr == 4 :
                self.amplitudes[m] = apply_velocity_correction( [self.amplitudes[m]], [self.pos_periods[m]], self.apply_vel_corr - 2, self.__lb_eb_splitting__ )
                self.errs[m] = apply_velocity_correction( [self.errs[m]], [self.pos_periods[m]], self.apply_vel_corr - 2, self.__lb_eb_splitting__ )

            if self.apply_vel_corr == 5 :
                self.amplitudes[m] = apply_velocity_correction( [self.amplitudes[m]], [self.pos_periods[m]], 3, self.__lb_eb_splitting__)
                self.errs[m] = apply_velocity_correction( [self.errs[m]], [self.pos_periods[m]], 3, self.__lb_eb_splitting__)


        print("This amps:")
        print(self.amplitudes)
        print("Errs:")
        print(self.errs)


    def get_stds(self) :
        boundaries = []
        for c in self.cell_edges :
            boundaries.append(c[0] - 1)
        boundaries.append(self.ntiles)

        mc_stds = []
        for i in range(len(self.cells)) :
            this_cell = self.amplitudes[:, boundaries[i]:boundaries[i+1]] ### choose the tiles from a row in a single cell, all 64 modules
            this_cell_stds = np.array([ np.std(m[m!=0.]) for m in this_cell ]) ### need to exclude any 0. in case masks applied (e.g. the cell-edge mask)
            mc_stds.append(this_cell_stds)

        mc_stds = np.array(mc_stds)
        self.mc_stds = np.swapaxes(mc_stds, 0, 1)


    def get_tile_coordinates_and_tids(self) :
        self.r, self.z_coordinates = get_tile_coordinates(self)
        self.tile_coordinates = np.array([ [z, self.r] for z in self.z_coordinates ])
        tid = TID()
        # self.tids, self.tid_errs = tid.get_tids(self.r, self.z_coordinates)
        self.tids, self.tid_errs = tid.get_tids(self.tile_coordinates)


    def __set_is_relative__(self) :
        self.__is_relative__ = True
        self.ytitle = "I/I_{0}"
        self.hname += '_irel'

    def plot_mod(self, mod) :
        amps = self.amplitudes[mod]
        errs = self.errs[mod]

        hname = self.hname+"_mod_"+str(mod+1)
        htitle = self.ytitle + ' mod_' + str(mod+1) + ';Tiles;' + self.ytitle

        h = np_to_histo(amps, errs, self.cell_edges, hname, htitle)
        hists = [h]
        c = comparison_plot(hname, *hists) #, legend_position = [0.7,0.3,0.9,0.3+len(hists)*0.05])
        c.cd()
        l_mod = TLine()
        l_mod.SetLineColor(1)
        l_mod.SetLineStyle(9)
        for e in self.cell_edges :
            l_mod.DrawLine(e[0]-1, c.GetUymin(), e[0]-1, c.GetUymax())

        c.SaveAs(hname+".pdf")

    # this one can in principle be obsoleted because plot_comparison can do the same if rows_alt is empty
    def plot(self, mod = []) :
        for m in range(64) :
            if len(mod) != 0 and m not in mod : continue
            amps = self.amplitudes[m]
            errs = self.errs[m]

            mod_str = str(m+1)
            if m < 9 : mod_str = "0" + mod_str

            hname = self.hname+"_mod_"+mod_str
            htitle = self.ytitle + ' mod_' + mod_str + ';Tiles;' + self.ytitle

            h = np_to_histo(amps, errs, self.cell_edges, hname, htitle)
            hists = [h]
            c = comparison_plot(hname, *hists) #, legend_position = [0.7,0.3,0.9,0.3+len(hists)*0.05])
            c.cd()
            l_mod = TLine()
            l_mod.SetLineColor(1)
            l_mod.SetLineStyle(9)
            for e in self.cell_edges :
                l_mod.DrawLine(e[0]-1, c.GetUymin(), e[0]-1, c.GetUymax())

            c.SaveAs(hname+".pdf")

    def average(self, rows) :
        """
        take the average over this row and the specified rows
        """
        for m in range(64) :
            for i in range(self.ntiles) :
                # get an array for each individual tile containing the elements to be averaged over
                avg_arr = []
                err_arr = []
                if self.amplitudes[m][i] != 0. :
                    avg_arr.append(self.amplitudes[m][i])
                    err_arr.append(self.errs[m][i])
                for r in rows :
                    if i >= len(r.amplitudes[m]) : continue # brute force to ignore last tiles, in case the average is taken on rows with different numbers of tiles
                    if r.amplitudes[m][i] != 0 :
                        avg_arr.append(r.amplitudes[m][i])
                        err_arr.append(r.errs[m][i])

                if len(avg_arr) == 0 :
                    self.amplitudes[m][i] = 0.
                    self.errs[m][i] = 0.
                else :
                    avg_arr =  np.array(avg_arr)
                    err_arr =  np.array(err_arr)
                    self.amplitudes[m][i] = np.average(avg_arr)
                    self.errs[m][i] = np.sqrt(np.sum(err_arr**2)) / float(len(err_arr))

        return self

    def i_rel(self, row_d0) :
        """
        take the relative intensity relative to row_date0
        """
        self.__set_is_relative__()
        for m in range(64) :
            for i in range(self.ntiles) :
                if row_d0.amplitudes[m][i] != 0 :
                    self.amplitudes[m][i] = self.amplitudes[m][i] / row_d0.amplitudes[m][i] 
                    # propogate the erros x/y: sqrt[ (1/y)^2 * sigma_x^2 + x^2/y^4 * sigma_y^2 ]
                    c_x = 1/(row_d0.amplitudes[m][i]**2)
                    c_y = self.amplitudes[m][i]**2 / row_d0.amplitudes[m][i]**4
                    self.errs[m][i] = np.sqrt(c_x*(self.errs[m][i]**2) + c_y*(row_d0.errs[m][i]**2))
                else :
                    self.amplitudes[m][i] = 0.
                    self.errs[m][i] = 0.
        return self



    def apply_mask(self, additional_mask = [], mask_cell_edges = False) :
        self.__apply_mask__ = True
        self.amplitudes = np.multiply(self.amplitudes, self.__mask__)
        self.errs = np.multiply(self.errs, self.__mask__)

        if len(additional_mask) != 0 :
            self.amplitudes = np.multiply(self.amplitudes, additional_mask)
            self.errs = np.multiply(self.errs, additional_mask)

        if mask_cell_edges :
            ### find the index of the first and last tile in each of the cells
            idx = []
            for c in self.cell_edges :
                idx.append(c[0] - 1) # beginning tiles
                if (c[0] - 2) > 0 : 
                    idx.append(c[0] - 2) # ending tiles

            idx.append(self.ntiles - 1) # the last cell

            for m in range(64) :
                self.amplitudes[m][idx] = 0.
                self.errs[m][idx] = 0.

        if self.lb_eb == "LB" :
            self.amplitudes[:, self.__lb_eb_splitting__:] = 0.
            self.errs[:, self.__lb_eb_splitting__:] = 0.
        if self.lb_eb == "EB" :
            self.amplitudes[:, :self.__lb_eb_splitting__] = 0.
            self.errs[:, :self.__lb_eb_splitting__] = 0.

        self.__apply_plot_mask__ = False

    def apply_plot_mask(self) :
        self.__apply_plot_mask__ = True
        self.__apply_mask__ = False

    def get_mask_for_mod(self, mod, x, x_err, hname, htitle, plot_index = 0) :
        """
        get mask for a module
        """
        this_mask = np.multiply(self.amplitudes[mod], self.__inverted_mask__[mod]) # get amps for only the special module tiles, set other normal ones to 0
        this_mask_err = np.multiply(self.errs[mod], self.__inverted_mask__[mod])
        hname = hname + "_mask"
        htitle = htitle.split(';')[0] + ' mask;' + htitle.split(';')[1] + ';' + htitle.split(';')[2]
        hmask = np_to_plot(this_mask, this_mask_err, x, x_err, hname, htitle, plot_index = plot_index)
        hmask.SetMarkerStyle(25)
        hmask.SetMarkerSize(hmask.GetMarkerSize()*1.8)
        hmask.SetLineWidth(1)
        return hmask

    def get_amplitude_plot_for_mod(self, mod, vs_z = False, vs_d = False, plot_index = 0, title_suffix = "", plot_pos_periods = False, plot_vel_corr = False, plot_stds = False) :
        """
        create histogram or TGraphErrors from the np array of amplitude for a single module
        either just a row of amplitudes (hist) or vs. z coordinate or vs the dose
        mod: the actual module number from 1-64
        """
        amps = self.amplitudes[mod]
        errs = self.errs[mod]

        if plot_pos_periods :
            amps = self.pos_periods[mod]
            errs = np.zeros(self.ntiles)

        if plot_vel_corr :
            amps = np.diff(self.pos_periods[mod])
            amps = np.insert(amps, 0, 0)
            errs = np.zeros(self.ntiles)

        if plot_stds :
            amps = self.mc_stds[mod]
            errs = np.zeros(len(amps))

        # compose the name and tile of this output plot
        mod_str = str(mod+1)
        if mod < 9 : mod_str = "0" + mod_str

        hname = self.hname + "_mod_"+mod_str + ("_vs_z" if vs_z else "") + ("_vs_d" if vs_d else "")
        x_title = "Tiles"
        if vs_z: x_title = "z [mm]"
        if vs_d: x_title = "Total ionising dose [Gy/fb^{-1}]"
        htitle = self.ytitle + ' mod_' + mod_str + ' ' + title_suffix + ';' + x_title + ';' + self.ytitle

        x = []
        x_err = []
        if vs_z :
            x = self.z_coordinates
            x_err = np.zeros(self.ntiles)
        elif vs_d :
            x = self.tids
            x_err = self.tid_errs

        h = np_to_plot(amps, errs, x, x_err, name = hname, title = htitle, plot_index = plot_index)
        h.SetMaximum(amps.max())
        if self.__is_relative__ and not plot_pos_periods and not plot_vel_corr and not plot_stds :
            h.SetMaximum(1.)
        hists = [h]

        ## adding the mask to the hist list
        if self.__apply_plot_mask__ :
            hists.append(self.get_mask_for_mod(mod, x, x_err, hname, htitle, plot_index))

        print(hists)
        for h in hists : print(h.GetName())

        return hists

    def plot_comparison_new(self, mod = [], rows_alt = {}, vs_z = False, vs_d = False, do_chi2_test = True, fixed_row_colour = False, yrange = [], plot_pos_periods = False, plot_vel_corr = False, plot_stds = False) :
        """
        a new version of self.plot_comparison, now is hopefully better factorised and uses self.get_amplitude_plot_for_mod
        rows_alt: { naming used in legend : an alternative row object to be compared to the nominal }
        do_chi2_test: only support the comparison of the nominal with the first alternative histo!!!
        """
        if vs_z or vs_d :
            self.get_tile_coordinates_and_tids()
            for key,r in rows_alt.items() :
                r.get_tile_coordinates_and_tids()

        for m in range(64) :
            if len(mod) != 0 and m not in mod : continue
            hists = self.get_amplitude_plot_for_mod(m, vs_z = vs_z, vs_d = vs_d, plot_index = (self.row_index-1 if fixed_row_colour else 0), plot_pos_periods = plot_pos_periods, plot_vel_corr = plot_vel_corr, plot_stds = plot_stds) # this one already contains the mask plot if requested

            # start to plot the alternative histograms to be compared to the nominal
            plot_index = 1
            for key,r in rows_alt.items() :
                this_row_hists = r.get_amplitude_plot_for_mod(m, vs_z = vs_z, vs_d = vs_d, plot_index = r.row_index-1 if fixed_row_colour else plot_index, title_suffix = key, plot_pos_periods = plot_pos_periods, plot_vel_corr = plot_vel_corr, plot_stds = plot_stds)
                for htmp in this_row_hists :
                    hists.append(htmp)
                plot_index += 1

            c = comparison_plot(hists[0].GetName(), yrange = yrange, *hists) #, legend_position = [0.7,0.3,0.9,0.3+len(hists)*0.05])
            c.cd()

            # plot the cell edges as verticle lines.
            # if plotting vs doses, can not draw cell edges as the points are reshuffled
            if not vs_d :
                l_mod = TLine()
                l_mod.SetLineColor(1)
                l_mod.SetLineStyle(9)
                for e in self.cell_edges :
                    x_line = e[0] # this is the actual tile index starting from 1
                    if vs_z :
                        r,z_coords = get_tile_coordinates(self)
                        x_line = z_coords[e[0] - 1]
                    l_mod.DrawLine(x_line, c.GetUymin(), x_line, c.GetUymax())

            if do_chi2_test and len(hists) > ( 2 if self.__apply_plot_mask__ else 1 ) and hists[0].IsA().InheritsFrom("TH1") :
                # only supports 2 plot comparison
                # KS and chi2 tests can only be done for histograms
                # get the two histograms to be compared
                htmp0 = hists[0]
                htmp1 = hists[( 2 if self.__apply_plot_mask__ else 1 )]
                n_tile_0 = htmp0.GetNbinsX()
                n_tile_1 = htmp1.GetNbinsX()
                __ntile_cap__ = n_tile_0 if n_tile_0 < n_tile_1 else n_tile_1
                ## brute force the two histograms to have the same number of bins, in case comparing e.g. A/C side with different number of tiles
                hcmp0 = TH1D(htmp0.GetName()+"_tmp", htmp0.GetName()+"_tmp", __ntile_cap__, 0, __ntile_cap__)
                hcmp1 = TH1D(htmp1.GetName()+"_tmp", htmp1.GetName()+"_tmp", __ntile_cap__, 0, __ntile_cap__)
                # fill the data
                for b in range(__ntile_cap__) :
                    if htmp0.GetBinContent(b+1) > 0.6 and htmp1.GetBinContent(b+1) > 0.6 :
                        hcmp0.SetBinContent(b+1, htmp0.GetBinContent(b+1))
                        hcmp0.SetBinError(b+1, htmp0.GetBinError(b+1))
                        hcmp1.SetBinContent(b+1, htmp1.GetBinContent(b+1))
                        hcmp1.SetBinError(b+1, htmp1.GetBinError(b+1))

                chi2 = hcmp0.Chi2Test(hcmp1, option = "WW CHI2")
                chi2_pndf = hcmp0.Chi2Test(hcmp1, option = "WW CHI2/NDF")
                ndf = 0 if chi2_pndf == 0 else int(chi2/chi2_pndf)
                test_output = "KS prob.: %.2f ; #chi^{2}/n.d.f. = %.2f / %i = %.2f" % (hcmp0.KolmogorovTest(hcmp1), chi2, ndf, chi2_pndf)
                print(test_output)
                lat = TLatex()
                lat.SetTextSize(0.045)
                lat.DrawLatex(5, .15, test_output)

            c.SaveAs(hists[0].GetName()+".pdf")

            hists = []
            del c,hists

        return 0




    ##### obsolete method for plotting single or comparison plots
    def plot_comparison(self, mod = [], rows_alt = {}, vs_z = False, vs_d = False, do_chi2_test = True) :
        """
        rows_alt: { naming used in legend : an alternative row object to be compared to the nominal }
        do_chi2_test: only support the comparison of the nominal with the first alternative histo!!!
        """
        __ntile_cap__ = 9999 # the cap that stores the number of tiles of the row in the comparison with the smallest number of tiles

        mask = special_module_mask(self.row_index, self.side)
        mask_alt = {}
        for key in rows_alt :
            mask_alt[key] = special_module_mask(rows_alt[key].row_index, rows_alt[key].side)
        for m in range(64) :
            if len(mod) != 0 and m not in mod : continue
            amps = self.amplitudes[m]
            errs = self.errs[m]

            if len(amps) < __ntile_cap__ : __ntile_cap__ = len(amps)

            mod_str = str(m+1)
            if m < 9 : mod_str = "0" + mod_str

            hname = self.hname+"_mod_"+mod_str
            htitle = self.ytitle + ' mod_' + mod_str + ';Tiles;' + self.ytitle

            h = 0
            if vs_z :
                r,z_coords = get_tile_coordinates(self)
                h = np_to_tgraph(z_coords, np.zeros(self.ntiles), amps, errs, hname, htitle)
            elif vs_d :
                r,z_coords = get_tile_coordinates(self)
                tid = TID()
                tids,tid_errs = tid.get_tids(r, z_coords)
                h = np_to_tgraph(tids, tid_errs, amps, errs, hname, htitle)
            else :
                h = np_to_histo(amps, errs, self.cell_edges, hname, htitle)
            h.SetMaximum(1.2)
            hists = [h]

            if self.__apply_plot_mask__ :
                this_mask = np.multiply(self.amplitudes[m], mask[m])
                this_mask_err = np.multiply(self.errs[m], mask[m])
                hname = hname + "_mask"
                htitle = self.ytitle + ' mod_' + mod_str + ' mask' + ';Tiles;' + self.ytitle
                hmask = np_to_histo(this_mask, this_mask_err, self.cell_edges, hname, htitle)
                hmask.SetMarkerStyle(25)
                hmask.SetMarkerSize(hmask.GetMarkerSize()*1.8)
                hmask.SetLineWidth(1)
                hists.append(hmask)

            # start to plot the alternative histograms to be compared to the nominal
            plot_index = 1
            for key,r in rows_alt.items() :
                hname = r.hname+"_mod_"+mod_str + "_" + key.replace(" ", "_")
                htitle = self.ytitle + ' mod_' + mod_str + ' ' + key + ';Tiles;' + self.ytitle
                h = np_to_histo(r.amplitudes[m], r.errs[m], r.cell_edges, hname, htitle, plot_index = plot_index)
                hists.append(h)

                if len(r.amplitudes[m]) < __ntile_cap__ : __ntile_cap__ = len(r.amplitudes[m])

                if self.__apply_plot_mask__ :
                    this_mask = np.multiply(r.amplitudes[m], mask_alt[key][m])
                    this_mask_err = np.multiply(r.errs[m], mask_alt[key][m])
                    hname = hname + "_mask"
                    htitle = self.ytitle + ' mod_' + mod_str + ' ' + key + ' mask' + ';Tiles;' + self.ytitle
                    hmask = np_to_histo(this_mask, this_mask_err, r.cell_edges, hname, htitle, plot_index = plot_index)
                    hmask.SetMarkerStyle(25)
                    hmask.SetMarkerSize(hmask.GetMarkerSize()*1.8)
                    hmask.SetLineWidth(1)
                    hists.append(hmask)

                plot_index += 1

            c = comparison_plot(hname, *hists) #, legend_position = [0.7,0.3,0.9,0.3+len(hists)*0.05])
            c.cd()
            l_mod = TLine()
            l_mod.SetLineColor(1)
            l_mod.SetLineStyle(9)
            for e in self.cell_edges :
                l_mod.DrawLine(e[0]-1, c.GetUymin(), e[0]-1, c.GetUymax())

            if do_chi2_test and len(hists) > ( 2 if self.__apply_plot_mask__ else 1 ) :
                # get the two histograms to be compared
                htmp0 = hists[0]
                htmp1 = hists[( 2 if self.__apply_plot_mask__ else 1 )]
                ## brute force the two histograms to have the same number of bins, in case comparing e.g. A/C side with different number of tiles
                hcmp0 = TH1D(htmp0.GetName()+"_tmp", htmp0.GetName()+"_tmp", __ntile_cap__, 0, __ntile_cap__)
                hcmp1 = TH1D(htmp1.GetName()+"_tmp", htmp1.GetName()+"_tmp", __ntile_cap__, 0, __ntile_cap__)
                # fill the data
                for b in range(__ntile_cap__) :
                    if htmp0.GetBinContent(b+1) > 0.6 and htmp1.GetBinContent(b+1) > 0.6 :
                        hcmp0.SetBinContent(b+1, htmp0.GetBinContent(b+1))
                        hcmp0.SetBinError(b+1, htmp0.GetBinError(b+1))
                        hcmp1.SetBinContent(b+1, htmp1.GetBinContent(b+1))
                        hcmp1.SetBinError(b+1, htmp1.GetBinError(b+1))

                chi2 = hcmp0.Chi2Test(hcmp1, option = "WW CHI2")
                chi2_pndf = hcmp0.Chi2Test(hcmp1, option = "WW CHI2/NDF")
                ndf = 0 if chi2_pndf == 0 else int(chi2/chi2_pndf)
                test_output = "KS prob.: %.2f ; #chi^{2}/n.d.f. = %.2f / %i = %.2f" % (hcmp0.KolmogorovTest(hcmp1), chi2, ndf, chi2_pndf)
                print(test_output)
                lat = TLatex()
                lat.SetTextSize(0.045)
                lat.DrawLatex(5, .15, test_output)

            c.SaveAs(hname+".pdf")

            hists = []
            del c,hists



    def get_module(self, mod, lb_eb = "") :
        """
        caveats! i'm losing the cell information here.
        when splitting the LB/EB, i no longer know what at the starting and ending cells
        """
        amps = self.amplitudes[mod]
        errs = self.errs[mod]
        if lb_eb == "LB" :
            amps = amps[:self.__lb_eb_splitting__]
            errs = errs[:self.__lb_eb_splitting__]
        elif lb_eb == "EB" :
            amps = amps[self.__lb_eb_splitting__:]
            errs = errs[self.__lb_eb_splitting__:]
        return amps,errs





###
###    """
###    backup methods. not to be used
###    """
###    def __init__(self, df, index, use_rdf, pmt = "avg", cells = [], side = 0, mod = -1) :
###        """
###        use_rdf: compulsory if you really want to use rdf for initialisation. otherwise the default
###        initialisation method is to use numpy to fill in data.
###        df: ROOT.RDataFrame object. This should be already filtered data for the row
###        index: row index, 1-11.
###        pmt: L, R or avg
###        """
###        self.df = df
###        self.index = index
###        self.ntiles = find_ntiles_in_row(self.index, side)
###        self.cells = cells if len(cells) != 0 else ROW_CELLS[self.index]
###        self.cell_edges = []
###        acc_ind = 0
###        for c in self.cells :
###            self.cell_edges.append([acc_ind + 1, c])
###            acc_ind += find_ntiles_in_cell_row(c, self.index, side)
###        self.pmt = pmt
###        self.__is_relative__ = False
###
###        # 2D map storuing amplitudes for the row x modules
###        self.amplitudes = np.array( [ np.zeros(self.ntiles) ]*64 ) # full map initialise to 0
###        self.errs = np.array( [ np.zeros(self.ntiles) ]*64 ) # full map initialise to 0
###        for m in range(64) :
###            if mod!= -1 and m!=mod : continue
###            m_str = str(m+1) if m+1 >= 10 else '0' + str(m+1)
###            mod = df.Filter("Module.find(\"" + m_str + "\") != std::string::npos")
###            for c in self.cells :
###                mod_cell = mod.Filter("Cell == \"" + c + "\"")
###                # choose PMT
###                if self.pmt == "L" : mod_cell = mod_cell.Filter("PMT == \"" + CELL_TILE_MAPPING[c]["PMTs"][0] + "\"")
###                elif self.pmt == "R" : mod_cell = mod_cell.Filter("PMT == \"" + CELL_TILE_MAPPING[c]["PMTs"][1] + "\"")
###
###                # convert to np array
###                mod_cell = mod_cell.AsNumpy(columns = ["Amplitudes", "LsCorr"])
###                if len(mod_cell["LsCorr"]) == 0 : continue # skip cell/modules without data
###
###                # here amps contain data from different PMTs!!! so [[], []]
###                amps = to_real_np(mod_cell["Amplitudes"])
###                lscorr = mod_cell["LsCorr"]
###
###                # apply laser corrections
###                amps = np.multiply(amps.transpose(), lscorr).transpose()
###                amp_errs = amps*0.016 # 1.6% from Adria
###
###                # get average of the two PMTs. will return the original value if only one PMT exist. now becomes []
###                amps = np.average(amps, axis = 0)
###                amp_errs = np.sum(np.sqrt(amp_errs**2)/2, axis = 0)
###
###                # get only the first ntiles values
###                ntiles = find_ntiles_in_cell_row(c, self.index, side)
###                amps = amps[:ntiles]
###                amp_errs = amp_errs[:ntiles]
###
###                # at least for side A, flip the elements to match the row alignment - does side C need the same?
###                amps = np.flip(amps)
###                amp_errs = np.flip(amp_errs)
###
###                print(c)
###                # fill the amps to the map
###                for i in range(ntiles) :
###                    self.amplitudes[m][local_to_global(c, self.index, i)] = amps[i]
###                    print(self.amplitudes[m][local_to_global(c, self.index, i)])
###                    self.errs[m][local_to_global(c, self.index, i)] = amp_errs[i]
###
###                print(self.amplitudes,self.errs)
###
###
