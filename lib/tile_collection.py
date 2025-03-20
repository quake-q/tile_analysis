from ratioplot import comparison_plot
from utils import *

from ROOT import TF1


class TileCollection(object) :
    """
    A collection of tiles.
    Doesn't restrict row/cell.
    But by default contains all 64 modules.
    """
    def __init__(self) :
        self.side = -1
        self.lb_eb = None
        self.row_indices = []
        self.row_index = 0

        self.amplitudes = np.empty((64, 0))
        self.errs = np.empty((64, 0))

        self.tile_coordinates = np.empty((0, 2))
        self.tids = np.empty((0,))
        self.tid_errs = np.empty((0,))

        self.x = [] ### initialise as empty list. this is used when no x axis coordinate is provided np_to_plot just take the index of the data as x axis
        self.x_err = []

        self.params_fit = None # a list of fit parameters
        self.errors_fit = None
        self.chi2_ndf_fit = None
        self.n_params = 0


        self.hname = ""

    def add_rows(self, rows = []) :
        self.row_indices = self.row_indices + [ r.row_index for r in rows ]

        sides = np.array([ r.side for r in rows ])
        if np.all(sides == sides[0]) :
            self.side = sides[0]
        else :
            exit("checkpoint: concatenating rows from different sides")

        ### compose part of the output name with row indices
        self.hname = "h_row_" + "".join([ str(i) for i in self.row_indices ])
        if self.side == 0 : self.hname += '_a'
        elif self.side == 1 : self.hname += '_c'

        lb_eb_list = np.array([ r.lb_eb for r in rows ])
        if np.all(lb_eb_list == lb_eb_list[0]) : ### only asign self.lb_eb value in case all consistent. otherwise remain None so will break when it's used
            self.lb_eb = lb_eb_list[0]

        for r in rows :
            self.amplitudes       = np.concatenate([self.amplitudes      , r.amplitudes      ], axis = 1) ### for amplitudes and errs can also use np.hstack((arr, new_data))
            self.errs             = np.concatenate([self.errs            , r.errs            ], axis = 1)
            self.tile_coordinates = np.concatenate([self.tile_coordinates, r.tile_coordinates])
            self.tids             = np.concatenate([self.tids            , r.tids            ])
            self.tid_errs         = np.concatenate([self.tid_errs        , r.tid_errs        ])

        pass

    def fit(self, func, init_param = [], vs_z = False, vs_d = False, mod = []) :
        """
        fit all 64 modules
        """
        if vs_z :
            self.x = self.tile_coordinates[:, 0]
            self.x_err = np.zeros(len(self.x))
        if vs_d :
            self.x = self.tids
            self.x_err = self.tid_errs

        params = []
        errors = []
        chi2_ndf = []
        for m in range(64) :
            amps = self.amplitudes[m]
            amps[amps < 0.6] = 0.
            #### std = np.std(amps[amps!=0.]) ### not needed for now
            errs = amps*0.016 #################!!!!!!!

            h = np_to_plot(amps, errs, self.x, self.x_err, self.hname % ("_mod_" +str(m)), self.hname % ("_mod_" + str(m)), for_fit = True) #### for tgraph will skip the empty points when created
            h.GetXaxis().SetLimits(0. if (self.x.min() / self.x.max() < 0.1) else (self.x.min() - (self.x.max() - self.x.min())/10.), self.x.max()*1.1);
            f = TF1("ftmp"+str(m), func)
            initial_param_vals = [0.1, 0.1] if len(init_param) == 0 else init_param
            f.SetParameters(*initial_param_vals)
            r = h.Fit(f, option = "E S") # using the default chi2 fit, which exclude empty bins and uses the bin error; E: improved minos error estimate; S: return fit results
            ps = []
            es = []
            this_chi2 = 0.
            if int(r) == 0 :
                for i in range(self.n_params) :
                    ps.append(r.Parameter(i))
                    es.append(r.ParError(i))
                this_chi2 = r.Chi2()/r.Ndf()
            else :
                for i in range(self.n_params) :
                    ps.append(0.)
                    es.append(0.)
                this_chi2 = 0.

            params.append(ps)
            errors.append(es)
            chi2_ndf.append(this_chi2)

            comparison_plot(self.hname % ("prod"+str(PROD_INDEX_EBC[m+1]) + "_mod"+str(m+1)), *[h, f])

            del h,f,r

        self.params_fit = np.array(params)
        self.errors_fit = np.array(errors)
        self.chi2_ndf_fit = np.array(chi2_ndf)


    def compare_fit_parameters(self, func, vs_z = False, vs_d = False, func_name = "", init_param = [], sort_by_prod_idx = True, ymax = []) :
        """
        compare the fit parameters for the 64 modules
        """
        f = TF1("ftmp", func)
        self.n_params = f.GetNpar()
        del f

        self.hname += "_%s_" + func_name ### func name appear at the end, after prod/mod numbers

        self.fit(func, vs_z = vs_z, vs_d = vs_d, init_param = init_param)

        if sort_by_prod_idx :
            seg = self.lb_eb
            if seg == None or seg == "" :
                exit("Error!!! can not sort by prod index, because we have a mixture of different segments")
            seg += "A" if self.side == 0 else "C"
            self.params_fit = sort_by_prod_index(self.params_fit, seg)
            self.errors_fit = sort_by_prod_index(self.errors_fit, seg)
            self.chi2_ndf_fit = sort_by_prod_index(self.chi2_ndf_fit, seg)

        #### to-do: need to figure out the range of the plot automatically!!! 
        ### chi2 needs to be scaled to show up properly in different parameter plots.
        ### calculate the normalisation factor
        ####
        scale_chi2_by = 1.

        ### the oroginal self.params/errors_fit are [64][npar]
        ### need to swap the axes
        params = np.swapaxes(self.params_fit, 0, 1)
        errors = np.swapaxes(self.errors_fit, 0, 1)
        for i in range(self.n_params) :
            module_or_production = "production" if sort_by_prod_idx else "module"
            h_chi2 = np_to_plot(self.chi2_ndf_fit * scale_chi2_by, np.zeros(len(self.chi2_ndf_fit)), name = "h_chi2_ndf", title = "#chi^{2}/ndf x %.3f;"%scale_chi2_by+module_or_production+" no.;p%i"%i, plot_index = 0)
            h_chi2.SetLineColor(kRed-9)
            h_chi2.SetFillColor(kRed-9)

            h_p = np_to_plot(params[i], errors[i], name = "h_p%i"%i, title = "p%i;"%i+module_or_production+" no.;p%i"%i, plot_index = 1)

            ### set the maximum to fit everything within the y axis range
            h_chi2.SetMaximum(max([h_chi2.GetMaximum(), h_p.GetMaximum()]))
            c_name = self.hname % ("__a__p%i"%i)
            c = comparison_plot( c_name, *[h_chi2, h_p], draw_options = ["hist", "ep"], yrange = ([] if len(ymax) == 0 else [0., ymax[i]]) , legend_position = [0.2, 0.78, 0.5, 0.88])
            c.cd()
            gPad.SetGridx()
            gPad.SetGridy()
            gPad.Update()
            c.SaveAs(c_name + ".pdf")
            del c,h_chi2,h_p

