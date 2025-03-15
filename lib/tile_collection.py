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
        self.side = 0

        self.amplitudes = None
        self.errs = None

        self.r = None
        self.z_coordinates = None
        self.tids = None
        self.tid_errs = None

        self.x = []
        self.x_err = []

        self.params_fit = None # a list of fit parameters
        self.errors_fit = None
        self.chi2_ndf_fit = None
        self.n_params = 0

    def add_rows(self) :
        pass

    def fit(self, func, vs_z = False, vs_d = False, mod = []) :
        """
        fit all 64 modules
        """
        if vs_z :
            self.x = self.z_coordinates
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

            h = np_to_plot(amps, errs, self.x, self.x_err, "htmp"+str(m), "htmp"+str(m), for_fit = True) #### for tgraph will skip the empty points when created
            h.GetXaxis().SetLimits(0. if (self.x.min() / self.x.max() < 0.1) else (self.x.min() - (self.x.max() - self.x.min())/10.), self.x.max()*1.1);
            f = TF1("ftmp"+str(m), func)
            f.SetParameters(*[0.1, 0.1]) ##### to-do: need to handle this more gracefully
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

            comparison_plot("hfit"+str(self.side)+"_prod"+str(PROD_INDEX_EBC[m+1])+"_mod"+str(m+1), *[h, f])

            del h,f,r

        self.params_fit = np.array(params)
        self.errors_fit = np.array(errors)
        self.chi2_ndf_fit = np.array(chi2_ndf)


    def compare_fit_parameters(self, func, vs_z = False, vs_d = False, sort_by_prod_idx = True) :
        """
        compare the fit parameters for the 64 modules
        """
        f = TF1("ftmp", func)
        self.n_params = f.GetNpar()
        del f

        self.fit(func, vs_z = vs_z, vs_d = vs_d)

        if sort_by_prod_idx :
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
            c = comparison_plot("h_p%i"%i, *[h_chi2, h_p], draw_options = ["hist", "ep"])
            c.cd()
            gPad.SetGridx()
            gPad.SetGridy()
            gPad.Update()
            c.SaveAs("h_p%i.pdf"%i)
            del c,h_chi2,h_p

