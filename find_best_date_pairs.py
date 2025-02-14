from lib.utils import *
from ROOT import *
from lib.objects import *



def find_best_date_pairs_for_row(r, side = 0) :
    rds = []
    dates = DATES
    for d in dates :
        df = read_files([INPUT_PREFIX + d + ".root"])
        rds.append(row(df, r, side = side, dates = [d], do_select_data = True))

    eff = {}
    n_dates = len(dates)
    for i in range(n_dates) :
        for j in range(i, n_dates) :
            if i==j : continue
            d_pair = DATES[i] + '__' + DATES[j]
            amp_or = np.multiply(rds[i].amplitudes, rds[j].amplitudes)
            eff[d_pair] = np.count_nonzero(amp_or)

    for e in sorted(eff.values()) :
        print(e,list(eff.keys())[list(eff.values()).index(e)])



if __name__ == "__main__":
    # find_best_date_pairs_for_row(1, side = 0)
    find_best_date_pairs_for_row(4, side = 0)
