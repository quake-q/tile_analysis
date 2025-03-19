from ROOT import TFile,TH1D,RDataFrame,TGraphErrors
import numpy as np
from itertools import product

from ratioplot import *
# from pandas import DataFrame

INPUT_PREFIX = "/eos/user/y/yaqin/TileCal/data/" # copy from Adria end of 2023
INPUT_PREFIX = "/afs/cern.ch/work/y/yaqin/TileCal/adria_data/"
INPUT_PREFIX = "/eos/user/y/yaqin/TileCal/data/2024_05/" # replicate of files from Adria's directory


DATES = [
    "2015_11_11", "2015_12_09", "2016_03_19", "2016_04_02", "2016_04_15",
    "2016_05_24", "2017_02_25", "2017_03_06", "2018_01_29", "2018_02_17",
    "2018_07_25", "2018_10_27", "2018_12_03", "2019_01_19",
]

"""
PMTs always alligned as [Left, Right]
nTiles contains no. of tiles for each row, separately for the A side and C side
"""
CELL_TILE_MAPPING = {
    "A1" : { "PMTs" : [ 2,  5], "Rows" : [1, 2, 3         ], "nTiles" : [[14, 13, 14            ], [13, 14, 13            ]], "LB_EB" : 0 },
    "A2" : { "PMTs" : [ 6,  9], "Rows" : [1, 2, 3         ], "nTiles" : [[13, 14, 13            ], [14, 13, 14            ]], "LB_EB" : 0 },
    "A3" : { "PMTs" : [10, 11], "Rows" : [1, 2, 3         ], "nTiles" : [[14, 14, 14            ], [14, 14, 14            ]], "LB_EB" : 0 },
    "A4" : { "PMTs" : [16, 19], "Rows" : [1, 2, 3         ], "nTiles" : [[14, 14, 14            ], [14, 14, 14            ]], "LB_EB" : 0 },
    "A5" : { "PMTs" : [20, 21], "Rows" : [1, 2, 3         ], "nTiles" : [[15, 15, 15            ], [15, 15, 15            ]], "LB_EB" : 0 },
    "A6" : { "PMTs" : [24, 25], "Rows" : [1, 2, 3         ], "nTiles" : [[16, 15, 16            ], [15, 16, 15            ]], "LB_EB" : 0 },
    "A7" : { "PMTs" : [28, 31], "Rows" : [1, 2, 3         ], "nTiles" : [[16, 16, 16            ], [16, 16, 16            ]], "LB_EB" : 0 },
    "A8" : { "PMTs" : [34, 37], "Rows" : [1, 2, 3         ], "nTiles" : [[17, 18, 17            ], [18, 17, 18            ]], "LB_EB" : 0 },
    "A9" : { "PMTs" : [38, 39], "Rows" : [1, 2, 3         ], "nTiles" : [[19, 18, 19            ], [18, 19, 18            ]], "LB_EB" : 0 },
    "A10": { "PMTs" : [48, 47], "Rows" : [1, 2, 3         ], "nTiles" : [[16, 16, 16            ], [16, 16, 16            ]], "LB_EB" : 0 },
    "A12": { "PMTs" : [ 8,  7], "Rows" : [1, 2, 3         ], "nTiles" : [[ 9,  9,  9            ], [ 9,  9,  9            ]], "LB_EB" : 1 },
    "A13": { "PMTs" : [12, 11], "Rows" : [1, 2, 3         ], "nTiles" : [[25, 25, 25            ], [25, 25, 25            ]], "LB_EB" : 1 },
    "A14": { "PMTs" : [22, 21], "Rows" : [1, 2, 3         ], "nTiles" : [[28, 28, 28            ], [28, 28, 28            ]], "LB_EB" : 1 },
    "A15": { "PMTs" : [30, 29], "Rows" : [1, 2, 3         ], "nTiles" : [[30, 30, 30            ], [30, 30, 30            ]], "LB_EB" : 1 },
    "A16": { "PMTs" : [42, 41], "Rows" : [1, 2, 3         ], "nTiles" : [[48, 48, 48            ], [48, 48, 48            ]], "LB_EB" : 1 },
    "B1" : { "PMTs" : [ 4,  3], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[15, 16, 15, 18, 17, 18], [16, 15, 16, 17, 18, 17]], "LB_EB" : 0 },
    "B2" : { "PMTs" : [ 8,  7], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[16, 15, 16, 18, 18, 18], [15, 16, 15, 18, 18, 18]], "LB_EB" : 0 },
    "B3" : { "PMTs" : [12, 13], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[15, 16, 15, 18, 18, 18], [16, 15, 16, 18, 18, 18]], "LB_EB" : 0 },
    "B4" : { "PMTs" : [18, 17], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[17, 16, 17, 19, 19, 19], [16, 17, 16, 19, 19, 19]], "LB_EB" : 0 },
    "B5" : { "PMTs" : [22, 23], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[16, 17, 16, 19, 19, 19], [17, 16, 17, 19, 19, 19]], "LB_EB" : 0 },
    "B6" : { "PMTs" : [30, 29], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[18, 18, 18, 20, 21, 20], [18, 18, 18, 21, 20, 21]], "LB_EB" : 0 },
    "B7" : { "PMTs" : [36, 35], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[19, 18, 19, 22, 21, 22], [18, 19, 18, 21, 22, 21]], "LB_EB" : 0 },
    "B8" : { "PMTs" : [42, 41], "Rows" : [4, 5, 6, 7, 8, 9], "nTiles" : [[20, 20, 20, 20, 20, 20], [20, 20, 20, 20, 20, 20]], "LB_EB" : 0 },
    "B9" : { "PMTs" : [46, 45], "Rows" : [4, 5, 6         ], "nTiles" : [[17, 18, 17            ], [18, 17, 18            ]], "LB_EB" : 0 }, # special cell at the end of LB
    "B11": { "PMTs" : [10,  9], "Rows" : [4, 5, 6, 7      ], "nTiles" : [[16, 16, 16, 16        ], [16, 16, 16, 16        ]], "LB_EB" : 1 },
    "B12": { "PMTs" : [16, 15], "Rows" : [4, 5, 6, 7      ], "nTiles" : [[27, 27, 27, 27        ], [27, 27, 27, 27        ]], "LB_EB" : 1 },
    "B13": { "PMTs" : [24, 23], "Rows" : [4, 5, 6, 7      ], "nTiles" : [[30, 30, 30, 30        ], [30, 30, 30, 30        ]], "LB_EB" : 1 },
    "B14": { "PMTs" : [34, 33], "Rows" : [4, 5, 6, 7      ], "nTiles" : [[32, 32, 32, 32        ], [32, 32, 32, 32        ]], "LB_EB" : 1 },
    "B15": { "PMTs" : [44, 43], "Rows" : [4, 5, 6, 7      ], "nTiles" : [[35, 35, 35, 35        ], [35, 35, 35, 35        ]], "LB_EB" : 1 },
    "C10": { "PMTs" : [ 6,  5], "Rows" : [      7, 8, 9   ], "nTiles" : [[                      ], [                      ]], "LB_EB" :-1 },
    "D0" : { "PMTs" : [ 1    ], "Rows" : [      10, 11    ], "nTiles" : [[40, 40                ], [40, 40                ]], "LB_EB" : 0 }, #???? no D0 on the C side?
    "D1" : { "PMTs" : [14, 15], "Rows" : [      10, 11    ], "nTiles" : [[40, 41                ], [41, 40                ]], "LB_EB" : 0 },
    "D2" : { "PMTs" : [26, 27], "Rows" : [      10, 11    ], "nTiles" : [[43, 43                ], [43, 43                ]], "LB_EB" : 0 },
    "D3" : { "PMTs" : [40, 43], "Rows" : [      10, 11    ], "nTiles" : [[50, 50                ], [50, 50                ]], "LB_EB" : 0 },
    "D4" : { "PMTs" : [ 4,  3], "Rows" : [      10, 11    ], "nTiles" : [[17, 17                ], [17, 17                ]], "LB_EB" :-1 },
    "D5" : { "PMTs" : [18, 17], "Rows" : [8, 9, 10, 11    ], "nTiles" : [[65, 65, 65, 65        ], [65, 65, 65, 65        ]], "LB_EB" : 1 },
    "D6" : { "PMTs" : [38, 37], "Rows" : [8, 9, 10, 11    ], "nTiles" : [[75, 75, 75, 75        ], [75, 75, 75, 75        ]], "LB_EB" : 1 },
}
ROW_CELLS = {
     1 : ["A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10", "A12", "A13", "A14", "A15", "A16" ],
     2 : ["A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10", "A12", "A13", "A14", "A15", "A16" ],
     3 : ["A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10", "A12", "A13", "A14", "A15", "A16" ],
     4 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "B9", "B11", "B12", "B13", "B14", "B15"],
     5 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "B9", "B11", "B12", "B13", "B14", "B15"],
     6 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "B9", "B11", "B12", "B13", "B14", "B15"],
     7 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "B11", "B12", "B13", "B14", "B15"],
     8 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "D5", "D6"],
     9 : ["B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "D5", "D6"],
    10 : ["D0", "D1", "D2", "D3", "D4", "D5", "D6"],
    11 : ["D0", "D1", "D2", "D3", "D4", "D5", "D6"],
}
SPECIAL_MC = [
    "EBA62_A12", "EBC35_A12", # smaller cell
    "EBA61_A12", "EBC36_A12", "EBA61_A14", "EBC36_A14",  # smaller cell
    "EBA60_A16", "EBC37_A16",  # smaller cell
    "EBA42_C10", "EBA55_C10", "EBC42_C10", "EBC55_C10", # Cell C10 is replaced by a single piece of the scintillator
    "EBA14_D4", "EBA18_D4", "EBA19_D4", "EBC14_D4", "EBC15_D4", "EBC19_D4", # Cell D4 is of reduced size
    # "EBA15", "EBC18", # D4 is merged with D5 and readout is done through usual D5 PMTs
    # PMTs 1,2,3,4 missing; # E3, E4 (crack scintillators) routed to usually empty holes 19,20
    # DIGI8 is shorter, half size, DMU0 missing ???
    # Bus board and motherboard #4 are smaller ???
    # Addder #1 is missing
    "EBA35_A12", "EBC62_A12", "EBA35_A14", "EBC62_A14", "EBA35_A16", "EBC62_A16", # Cell A12, A14 and A16 are smaller
    "EBA36_A12", "EBC61_A12", "EBA36_A14", "EBC61_A14", "EBA36_A16", "EBC61_A16", # Cell A12, A14 and A16 are smaller
    "EBA37_A12", "EBC60_A12", "EBA37_A14", "EBC60_A14", "EBA37_A16", "EBC60_A16", # Cell A12, A14 and A16 are smaller
    "EBA39_C10", "EBA40_C10", "EBA41_C10", "EBA56_C10", "EBA57_C10", "EBA58_C10", "EBC39_C10", "EBC40_C10", "EBC41_C10", "EBC56_C10", "EBC57_C10", "EBC58_C10", # Cell C10 is replaced by a single piece of the scintillator
]

# https://atlas-geo.web.cern.ch/node_tag_browser.php / TileModule
# EBC instrumentation map: https://indico.cern.ch/event/410780/contributions/1868383/subcontributions/163012/attachments/832978/1153188/jun23-instr.pdf
PROD_INDEX_EBC = {
     1 :  7,
     2 : 14,
     3 : 10,
     4 : 18,
     5 : 32,
     6 : 33,
     7 : 25,
     8 : 21,
     9 :  5,
    10 : 34,
    11 : 31,
    12 : 26,
    13 : 41,
    14 : 45,
    15 : 43,
    16 : 40,
    17 : 22,
    18 : 64,
    19 : 46,
    20 : 23,
    21 :  1,
    22 : 19,
    23 :  3,
    24 : 17,
    25 : 27,
    26 : 37,
    27 : 12,
    28 :  6,
    29 :  4,
    30 :  9,
    31 :  2,
    32 :  8,
    33 : 15,
    34 : 39,
    35 : 58,
    36 : 60,
    37 : 62,
    38 : 50,
    39 : 52,
    40 : 56,
    41 : 54,
    42 : 49,
    43 : 28,
    44 : 16,
    45 : 47,
    46 : 13,
    47 : 35,
    48 : 42,
    49 : 24,
    50 : 44,
    51 : 20,
    52 : 11,
    53 : 30,
    54 : 36,
    55 : 48,
    56 : 55,
    57 : 53,
    58 : 57,
    59 : 51,
    60 : 63,
    61 : 61,
    62 : 59,
    63 : 29,
    64 : 38,
}

PROD_INDEX_EBA = {
     1 : 34,
     2 : 14,
     3 : 43,
     4 : 23,
     5 :  7,
     6 : 32,
     7 : 15,
     8 : 21,
     9 : 42,
    10 :  8,
    11 : 19,
    12 : 28,
    13 :  3,
    14 : 40,
    15 : 64,
    16 : 30,
    17 : 20,
    18 : 39,
    19 : 41,
    20 :  9,
    21 : 18,
    22 :  1,
    23 : 33,
    24 : 11,
    25 : 12,
    26 : 22,
    27 :  2,
    28 : 38,
    29 : 13,
    30 : 29,
    31 :  4,
    32 : 26,
    33 : 44,
    34 : 31,
    35 : 58,
    36 : 60,
    37 : 62,
    38 : 50,
    39 : 49,
    40 : 51,
    41 : 52,
    42 : 54,
    43 : 45,
    44 : 36,
    45 :  6,
    46 : 46,
    47 : 27,
    48 : 17,
    49 : 37,
    50 : 47,
    51 : 10,
    52 : 16,
    53 : 35,
    54 : 24,
    55 : 55,
    56 : 53,
    57 : 56,
    58 : 57,
    59 : 48,
    60 : 63,
    61 : 61,
    62 : 59,
    63 : 25,
    64 :  5,
}

# The input array (arr) is originally in the sequence of module number. can be any value related to the module.
# Order the array according production index
def sort_by_prod_index(arr, seg) :
    tmp = {}
    if seg == "EBA" :
        tmp = PROD_INDEX_EBA
    elif seg == "EBC" :
        tmp = PROD_INDEX_EBC
    else :
        print("No production index defined for",seg)
        exit(1)

    prod_indx = np.array(list(tmp.values()))

    # argsort returns the indices that would sort the array in ascending order
    return np.array(arr)[prod_indx.argsort()]

def local_to_global(cell, row, index_local, side = 0) :
    """
    side: A: 0, C: 1
    """
    cells = ROW_CELLS[row]
    # find all previous cells
    cells = cells[:cells.index(cell)]
    return sum([ find_ntiles_in_cell_row(c, row, side) for c in cells ]) + index_local

def special_module_mask(row, side) :
    """
    this creates a mask for a given row.
    the row is assumed to contain only the "normal" cells, i.e. no C or E cells. this is encoded in ROW_CELLS
    """
    # total number of tiles in the row
    ntiles = find_ntiles_in_row(row, side)
    # 2D map storing amplitudes for the row x modules
    mask = np.array( [ np.zeros(ntiles) ]*64 ) # full map initialise to 0

    for mc in SPECIAL_MC :
        module = mc.split("_")[0]
        c = mc.split("_")[1]
        if not c in ROW_CELLS[row] : continue # skip any special MC with a cell that's not taken into account in this row
        m = int(module[3:]) - 1

        # number of tiles in this cell in this row
        ntiles = find_ntiles_in_cell_row(c, row, side)
        if ntiles != -1 :
            for i in range(ntiles) :
                mask[m][local_to_global(c, row, i, side)] = 1.

    return mask


def find_ntiles_in_cell_row(cell, row, side = 0) :
    # check if row contains the specified cell. if not, return -1
    if row not in CELL_TILE_MAPPING[cell]["Rows"] : return -1
    row_index = CELL_TILE_MAPPING[cell]["Rows"].index(row)

    return CELL_TILE_MAPPING[cell]["nTiles"][side][row_index]

def find_ntiles_in_row(row, side = 0) :
    return sum([ find_ntiles_in_cell_row(c, row, side) for c in ROW_CELLS[row] ])
#### These don't work because the aligments are different in different maps.... 
### EB_CELLS_IN_MAP = [
###     "A16", "A15", "A14", "A13", "A12",
###     "B15", "B14", "B13", "B12", "B11",
###     "C10",
###     "D6", "D5", "D4",
### ]
### 
### LB_CELLS_IN_MAP = [
###     "A10", "A9", "A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1",
###     "B9", "B8", "B7", "B6", "B5", "B4", "B3", "B2", "B1",
###     "D3", "D2", "D1", "D0",
### ]
### def find_bin_in_map(cell, module) :
###     cell_list = []
###     if module[0] == "L" :
###         cell_list = LB_CELLS_IN_MAP
###     elif module[0] == "E" :
###         cell_list = EB_CELLS_IN_MAP
### 
###     if len(cell_list) == 0 : exit("did not find corresponding cell alignment for module",module)
### 
###     return [ cell_list.index(cell) + 1, int(module[3:]) ]


def get_status_map(date, segment) :
    """
    Get the status map for a segment (EBA/C and LBA/C) on a date.
    Each date is contained in a file.
    Each file contains maps for all four segments.
    """
    f_name = INPUT_PREFIX + date + ".root"
    f = TFile.Open(str(f_name), "READ")
    c = f.Get(str(date)).Get(str("Status_"+segment))
    h = 0

    for p in c.GetListOfPrimitives() :
        if p.IsA().InheritsFrom("TPad") :
            for pp in p.GetListOfPrimitives() :
                if pp.IsA().InheritsFrom("TH2"):
                    h = pp

    if h == 0 : exit("No status map found for",date,segment)
    else : return h

def draw_status_map(date, segment) :
    """
    Get the status map for a segment (EBA/C and LBA/C) on a date.
    Each date is contained in a file.
    Each file contains maps for all four segments.
    """
    f_name = INPUT_PREFIX + date + ".root"
    print("reading file",f_name)
    f = TFile.Open(str(f_name), "READ")
    c = f.Get(str(date)).Get(str("Status_"+segment))
    h = 0

    for p in c.GetListOfPrimitives() :
        if p.IsA().InheritsFrom("TPad") :
            for pp in p.GetListOfPrimitives() :
                if pp.IsA().InheritsFrom("TH2"):
                    h = pp
    c.cd()
    print(h)
    if h :
        h.Draw("COLZ same")
    gPad.RedrawAxis("g")
    c.Modified()
    c.SaveAs("Status_" + date + "_" + segment + ".pdf")
    return c

def get_status_from_map(smap, cell, module) :
    # get list of bin labels
    cells_in_map = []
    for b in range(smap.GetNbinsX()) :
        cells_in_map.append(str(smap.GetXaxis().GetBinLabel(b+1)))
    return smap.GetBinContent(cells_in_map.index(cell)+1, int(module[3:]))

def read_files(flist) :
    print('Reading', flist)
    return RDataFrame('Results', flist)

def print_modules(modules, print_amp = False, print_branches = ([], -1)) :
    """
    modules is a ROOT RDataFrame
    """
    col = ['Date', 'Module', 'Cell', 'Row', 'PMT']
    if 'Cell_Module' in modules.GetColumnNames() : col = col + ['Cell_Module']
    col = list(set(col + print_branches[0]))
    modules_np = modules.AsNumpy(columns=col)
    l_dat = sorted([str(x) for x in set(modules_np['Date'])])
    l_cel = sorted([str(x) for x in set(modules_np['Cell'])])
    l_mod = sorted([str(x) for x in set(modules_np['Module'])])
    l_row = list(set(modules_np['Row']))
    l_pmt = list(set(modules_np['PMT']))
    print("=======================================")
    print("Total of:")
    print(len(l_dat),"dates:",l_dat)
    print(len(l_cel),"cell families:",l_cel)
    print(len(l_mod),"modules:",l_mod)
    print( ( len(set(modules_np['Cell_Module'])) if "Cell_Module" in modules_np.keys() else "unkonwn" ) , "cell_modules")
    print(len(l_row),"rows:",l_row)
    print(len(l_pmt),"PMTs:",l_pmt)
    print("Total",len(modules_np['Date']),"data entries, each corresponding to one PMT in a row in a cell.")

    if print_amp :
        i = 0
        for amp in modules.AsNumpy(columns=['Amplitudes'])['Amplitudes'] :
            if i > 10 : break
            print(amp)
            i += 1

    if len(print_branches[0]) != 0 :
        print(', '.join(print_branches[0]))
        i = 0
        while i < (len(modules_np['Module']) if print_branches[1] == -1 else print_branches[1]) :
            line = ""
            for branch in print_branches[0] :
                line += str(modules_np[branch][i]) + ", "
            print(line)
            i += 1

    print("=======================================")
    return

def remove_bad_status(rdf, dates = [], segs = []) :

    rdf = rdf.Define("Module_Cell", "Module+\"_\"+Cell")
    np_rdf = rdf.AsNumpy(columns = ["Date", "Module_Cell"])

    if len(dates) == 0 :
        dates = [ str(d) for d in set(np_rdf["Date"]) ]

    if len(segs) == 0 :
        segs = list(set([ m.c_str()[:3] for m in np_rdf["Module_Cell"] ]))

    module_cell = [ str(mc) for mc in set(np_rdf["Module_Cell"]) ]
    sel_strs = {}
    for d in dates :
        bad_mc = []
        for s in segs :
            # get a single map histo
            smap = get_status_map(d, s)
            # collect all bad mod_cell that can be retrieved from this map
            for mc in module_cell :
                m = mc.split("_")[0]
                c = mc.split("_")[1]
                if s != m[:3] : continue # skip the mod_cell that are not in this map
                if get_status_from_map(smap, c, m) != 1 : # bad status: != 1
                    bad_mc.append(mc)

        sel_strs[d] = sorted(bad_mc)

    # compose the selection str
    l_str = ""
    for d,bad_mc in sel_strs.items() :
        l_str += "set<string> l_" + d + " = {\"" + "\", \"".join(bad_mc) + "\"}; "
    r_str = []
    for d in sel_strs.keys() :
        r_str.append( "((Date == \"" + d + "\") && (l_" + d + ".find(Module_Cell) == l_" + d + ".end()))" )
    r_str = "return " + " || ".join(r_str) + " ;"
    #sel_str = "set<string> l = {\"" + "\", \"".join(bad_mc) + "\"}; return (Date == \"" + d + "\") && (l.find(Module_Cell) == l.end());"

    rdf = rdf.Filter(l_str + r_str, "remove bad status")
    # rdf = rdf.Filter("Module_Cell == \"LBA03_A1\"", "test")
    rdf = rdf.Filter("NTp == 0", "NTp == 0")
    return rdf

#def find_good_runs(date, cell, module) :
#    f_name = INPUT_PREFIX + date + ".root"
#    f = TFile.Open(str(f_name), "READ")
#    d = f.Get(str(date))
#    t = d.Get("Good_runs")
#    rdf = ROOT.RDataFrame(t)
#    rdf = rdf.Filter("Module == \"" + module + "\" && Cell == \"" + cell + "\"")
#    np_rdf = rdf.AsNumpy(columns = ["Runs"])
#    np_good_runs = to_real_np(np_rdf["Runs"])
#    if len(np_good_runs) == 0 : return -1
#    elif len(np_good_runs) > 1 : exit("duplicated entry for",cell,module,"in",date)
#    else :
#        np_good_runs = np_good_runs[0]
#    idx_good_runs = np.where(np_good_runs != -1)
#    print(idx_good_runs,len(idx_good_runs),type(idx_good_runs))
#    if idx_good_runs.size == 0 : return -1
#    print(np_good_runs,type(np_good_runs))
#    if np_good_runs[idx_good_runs[0]] == 9830 :
#        print(np_good_runs[idx_good_runs[0]])
#    return int(np_good_runs[idx_good_runs[0]])

def find_good_runs(date) :
    f_name = INPUT_PREFIX + date + ".root"
    f = TFile.Open(str(f_name), "READ")
    d = f.Get(str(date))
    t = d.Get("Good_runs")
    rdf = RDataFrame(t)
    np_rdf = rdf.AsNumpy(columns = ["Cell","Module","Runs"])
    np_mods = np.array([ str(m) for m in np_rdf["Module"] ])
    np_cells = np.array([ str(c) for c in np_rdf["Cell"] ])
    np_runs = np_rdf["Runs"]

    good_runs = {}
    for m in sorted(set(np_mods)) :
        IDX_MOD = np.where(np_mods == m)
        for c in sorted(set(np_cells)) :
            IDX_CELL = np.where(np_cells == c)
            IDX = np.intersect1d(IDX_MOD, IDX_CELL)
            this_mc = m+"_"+c
            for i in IDX :
                for r in np_runs[i] :
                    if r == -1 : continue
                    if this_mc not in good_runs :
                        good_runs[this_mc] = [r]
                    else :
                        good_runs[this_mc].append(r)
    #for item in good_runs.items() :
    #    print(item)
    return good_runs


#def get_good_run(date, cell, module) :
#    return -1
    

def remove_bad_runs(rdf, dates) :
    """
    rdf: the rdf to be filtered
    dates: the dates to be looped over
    """
    # add the Module_Cell branch if not already in
    if "Module_Cell" not in rdf.GetDefinedColumnNames() :
        rdf = rdf.Define("Module_Cell", "Module+\"_\"+Cell")

    np_rdf = rdf.AsNumpy(columns = ["Date"])
    if len(dates) == 0 :
        dates = [ str(d) for d in set(np_rdf["Date"]) ]

    # create an empty dict to store { date : [ good_run_list] }
    good_runs_dict = {}
    for d in dates :
        good_runs = find_good_runs(d) # obtain a dict of { Module_Cell : good_run } from the Good_runs tree in the file

        rdf_tmp = rdf.Filter("Date == \"" + d + "\"")
        np_rdf = rdf_tmp.AsNumpy(columns = ["Module_Cell", "Run"])
        np_mc = np.array([ str(mc) for mc in np_rdf["Module_Cell"] ])
        np_run = np_rdf["Run"]

        # loop over the rdf to read Run and Module_Cell branches
        # create a tmp_dict of { Module_Cell : [runs] }
        tmp_dict = {}
        for this_r,this_mc in zip(np_run,np_mc) :
            if this_mc not in tmp_dict :
                tmp_dict[this_mc] = [this_r]
            else :
                tmp_dict[this_mc].append(this_r)

        # loop over tmp_dict, find the Module_Cell that has more than one runs stored
        # then choose the good run from the dict good_runs
        this_dict = {}
        for mc in tmp_dict.keys() :
            if len(set(tmp_dict[mc])) > 1 :
                this_dict[mc] = good_runs[mc][0] if len(good_runs[mc]) != 0 else -1
            elif int(tmp_dict[mc][0].c_str()[2:]) != good_runs[mc][0] :
                print(mc+':::SHIITTTT the good run in the GRL is not stored in the nominal data tree ')

        print(this_dict)
        good_runs_dict[d] = this_dict

    for d in dates :
        bad_runs_str = ' || '.join([ "(Module_Cell == \"" + item[0] + "\" && Run != \"cs" + ("0" if item[1] < 1e4 else "") + str(item[1]) + "\")" for item in good_runs_dict[d].items() ])
        if bad_runs_str != '' :
            d_str = "!( Date == \"" + d + "\" && (" + bad_runs_str + ") )"
            rdf = rdf.Filter(d_str, "remove bad runs for  "+d)
        else :
            print('No bad runs to be removed')

    return rdf


def select_data(rdf, dates = [], segments = [], layers = [], cell_families = [], sides = [], modules = [], rows = [], tiles = [], cutflow = False, do_remove_bad_status = True, do_remove_bad_runs = True) :
    rdf_filtered = rdf
    if len(dates+segments+layers+cell_families+sides+modules+rows+tiles) == 0 and not do_remove_bad_status and not do_remove_bad_runs :
        print("No filter applied, returning the original rdf")
        return rdf_filtered
    if len(dates) != 0 :
        str_filt = " || ".join([ "Date == \"" + date + "\"" for date in dates ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting dates " + ", ".join(dates))
        rdf_filtered.Report()
    if len(layers) != 0:
        str_filt = " || ".join([ "Cell.c_str()[0] == \'" + layer + "\'" for layer in layers ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting layers " + ", ".join(layers))
    if len(cell_families) != 0 :
        str_filt = " || ".join([ "Cell == \"" + cell_family + "\"" for cell_family in cell_families ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting cell_families " + ", ".join(cell_families))
    if len(segments) != 0:
        str_filt = " || ".join([ "Module.find(\"" + segment + "\") != std::string::npos" for segment in segments ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting segments " + ", ".join(segments))
    if len(sides) != 0:
        str_filt = " || ".join([ "Module.c_str()[2] == \'" + side + "\'" for side in sides ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting sides " + ", ".join(sides))
    if len(modules) != 0 :
        str_filt = " || ".join([ "Module == \"" + module + "\"" for module in modules ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting modules " + ", ".join(modules))

    rdf_filtered = rdf_filtered.Define("Cell_Module", "Cell+\"_\"+Module")

#    if do_remove_bad_status :
#        # filter out bad data according the fit results. good date are required to have NTp == 0 and status == 1 for all rows in a cell
#        if cutflow : ("\n.................................bad rows.................................")
#        # 1) NTp == 0; should be done before checking status? because special rows can have good fits and bad fits at the same time
#        rdf_filtered = rdf_filtered.Filter("NTp == 0", "selecting NTp == 0")
#        # now I need to remove the leakage row of the B cells row 3
#        rdf_filtered = rdf_filtered.Filter("!(Cell.c_str()[0] == \'B\' && Row == 3)", "remove B cell/row 3 from the decision of the bad cells")
#        # similarly remove the leakage rows for D cells, for D0-D4 row 9, for D5-D6 row 7
#        rdf_filtered = rdf_filtered.Filter("!(Cell.c_str()[0] == \'D\' && (Cell.c_str()[1] == \'0\' || Cell.c_str()[1] == \'1\' || Cell.c_str()[1] == \'2\' || Cell.c_str()[1] == \'3\' || Cell.c_str()[1] == \'4\') && Row == 9)", "remove D0-D4 cell, leakage row 9")
#        rdf_filtered = rdf_filtered.Filter("!(Cell.c_str()[0] == \'D\' && (Cell.c_str()[1] == \'5\' || Cell.c_str()[1] == \'6\') && Row == 7)", "remove D5-D6 cell, leakage row 7")
#        # 2) check status: find entries with status != 1 (meaning bad fit), check the corresponding cell_module, and compose a unique list of cell_module with >= 1 bad rows
#        if cutflow : ("Number of cell_modules before removal:",len(set(rdf_filtered.AsNumpy(columns = ["Cell_Module"])['Cell_Module'])))
#        bad_rows = rdf_filtered.Filter("status != 1", "status != 1")
#        if cutflow : print_modules(bad_rows)
#        if cutflow: bad_rows.Report().Print()
#        np_bad_rows = bad_rows.AsNumpy(columns = ["Cell_Module"])
#        l_bad_cell_modules = [ str(cell_module) for cell_module in set(np_bad_rows["Cell_Module"]) ]
#        if cutflow : ("removed",len(l_bad_cell_modules),"bad cell_modules")
#        rdf_filtered = rdf_filtered.Filter("set<string> l = {\"" + "\", \"".join(l_bad_cell_modules) + "\"}; return l.find(Cell_Module) == l.end();", "remove cell_modules with bad status")
#        if cutflow : (".................................bad rows.................................\n")


    if len(rows) != 0 :
        str_filt = " || ".join([ "Row == " + str(row) for row in rows ])
        rdf_filtered = rdf_filtered.Filter(str_filt, "selecting rows " + ", ".join([ str(row) for row in rows ]))

    if len(tiles) != 0 :
        print() # here need to manipulate data already

    if do_remove_bad_status :
        rdf_filtered = remove_bad_status(rdf_filtered, dates = dates, segs = segments)
    if do_remove_bad_runs :
        rdf_filtered = remove_bad_runs(rdf_filtered, dates = dates)

    if cutflow : rdf_filtered.Report().Print()

    return rdf_filtered


def apply_velocity_correction(amps, pos_periods, corr_type, lb_eb_split = 0) :
    if corr_type == 0 : return amps

    ### here amps and pos_periods can be a list of list, e.g. [[pmtL], [pmtR]], or [[row1], [row2], [row3]]
    corr_list = []
    for i_list in range(len(amps)) :
        if lb_eb_split :
            pos_split = np.split(pos_periods[i_list], [lb_eb_split])
        else:
            pos_split = [pos_periods[i_list]]

        this_corr_splits = []
        for pos_part in pos_split :
            this_corr = np.diff(pos_part)
            #### some cell-modules contain less tiles than others - seems A16? not sure which module
            ##### could be the modules that are cut (see special modules)? didn't find any from the plots... 
            ### in these cases will get unreasonable diff from pos_periods. need to trim anything > 3 or < -3
            this_corr = np.where(this_corr < 2., this_corr, 0.)
            this_corr = np.where(this_corr > -2., this_corr, 0.)

            ### figure out if pos_period is in descending or ascending order
            if np.all(this_corr >= 0) :
                pass
            elif np.all(this_corr <= 0) :
                this_corr = np.flip(this_corr)
            else :
                print(this_corr)
                exit("checkpoint")

            if corr_type == 1 :
                this_corr = np.append(this_corr, this_corr[-1]) # take the same correction for the last tile as the second last one
            if corr_type == 2 :
                this_corr = np.insert(this_corr, 0, this_corr[0])

            if corr_type == 3 : ### take the average of two adjacent corrections, to then apply to the tile in the middle of the two corrections (velocity param)
                this_corr = (this_corr[:-1] + this_corr[1:]) / 2. ## alternative method is np.convolve(arr, [0.5, 0.5], mode='valid')
                ### now add 0. to the beginning and the end of the correction list
                this_corr = np.append(this_corr, 0.)
                this_corr = np.insert(this_corr, 0, 0.)

            if np.all(this_corr <= 0) :
                this_corr = this_corr * -1.
                this_corr = np.flip(this_corr)

            this_corr_splits.append(this_corr)

        # Merge back the corrections for the full array
        this_corr = np.concatenate(this_corr_splits)
        corr_list.append(this_corr)

    corr_list = np.array(corr_list)

    return np.where(corr_list != 0, amps / corr_list, 0.)



def to_real_np(list_of_rvec) :
    return np.array( [ list(x) for x in list_of_rvec ] )


def np_to_histo(r, r_err, cell_edges = [], hname = "", htitle = "", plot_index = 0) :
    h = TH1D(hname, hname, len(r), 1, len(r)+1)
    for b in range(len(r)) :
        h.SetBinContent(b+1, r[b])
        h.SetBinError(b+1, r_err[b])

    h.SetTitle(htitle)
    for e in cell_edges :
        if e[0] < h.GetNbinsX() :
            h.GetXaxis().SetBinLabel(e[0], e[1])

    SetStyleHnComp(h, index = plot_index)
    h.GetXaxis().SetLabelSize(h.GetXaxis().GetLabelSize()/5*3)
    h.SetMarkerSize(h.GetMarkerSize()/5*3)

    return h

def np_to_tgraph(x, x_err, y, y_err, gname = "", gtitle = "", plot_index = 0) :

    print(x)
    print(x_err)
    print(y)
    print(y_err)
    g = TGraphErrors()
    g.SetName(gname)
    for i in range(len(x)) :
        g.AddPointError(x[i], y[i], x_err[i], y_err[i])

    g.SetTitle(gtitle)

    SetStyleHnComp(g, index = plot_index)
    g.GetXaxis().SetLabelSize(g.GetXaxis().GetLabelSize()/5*3)
    g.SetMarkerSize(g.GetMarkerSize()/5*3)

    print(g.GetN())

    return g


def np_to_plot(y, y_err, x = [], x_err = [], name = "", title = "", plot_index = 0, for_fit = False) :
    """
    converts an np array to either a ROOT 1D hist or TGraphErrors.
    if 1D hist, the array y will be used to create a histogram with len(y) bins
    if non-empty x/x_err, will create a TGraphErrors.
    """
    h = 0
    if len(x) == 0 and len(x_err) == 0 :
        h = TH1D(name, name, len(y), 1, len(y)+1)
        for b in range(len(y)) :
            h.SetBinContent(b+1, y[b])
            h.SetBinError(b+1, y_err[b])

        h.SetTitle(title)
        ### this part is not implemented in this new function yet. not dealing with the cell edges yet as not necessarily needed. only for cosmetics
        ### for e in cell_edges :
        ###     if e[0] < h.GetNbinsX() :
        ###         h.GetXaxis().SetBinLabel(e[0], e[1])

    else :
        h = TGraphErrors()
        h.SetName(name)
        for i in range(len(x)) :
            if for_fit and (y[i] == 0 and y_err[i] == 0) : continue ### skip the empty points when creating the tgraph
            h.AddPointError(x[i], y[i], x_err[i], y_err[i])

        h.SetTitle(title)


    SetStyleHnComp(h, index = plot_index)
    h.GetXaxis().SetLabelSize(h.GetXaxis().GetLabelSize()/5*3)
    h.SetMarkerSize(h.GetMarkerSize()/5*3)

    return h


if __name__ == "__main__":
    """
    code for testing the functions
    """
    ROOT.EnableImplicitMT()
    ROOT.EnableThreadSafety()

    test_piece = 3

    # test if all dates have the corresponding status map for all segments
    if test_piece == 0 : 
        segs = ["EBA", "EBC", "LBA", "LBC"]
        for seg in seg :
            h = get_status_map(DATES[0], seg)
            print(h.GetBinContent(10,20))
            for i in range(h.GetNbinsX()) :
                b = i+1
                print(h.GetXaxis().GetBinLabel(b))

        for d in DATES :
            for s in segs :
                h = get_status_map(d, s)
                print(h.GetName())

                # print(get_status_from_map(h, "A1", "LBA03"))

    # print out information for each individual cell, will show what PMTs and rows each cell has
    if test_piece == 1 :
        rdf = read_files([INPUT_PREFIX+"/"+date+".root" for date in DATES])
        print_modules(rdf)

        print_modules(select_data(rdf, cell_families = ["B12"], cutflow = True))

        # print number of rows for each cell
        for cell in LB_CELLS_IN_MAP : # EB_CELLS_IN_MAP : #
            this_cell_rdf = select_data(rdf, cell_families = [cell])
            print_modules(this_cell_rdf)

    # find the number of tiles for all cells
    if test_piece == 2 :
        rdf = read_files([INPUT_PREFIX+"/"+date+".root" for date in DATES])
        cells = sorted(LB_CELLS_IN_MAP + EB_CELLS_IN_MAP)
        for cell in cells :
            if cell == "C10" : continue
            for row in CELL_TILE_MAPPING[cell]["Rows"] :
                rdf_cell = select_data(rdf, cell_families = [cell], rows = [row], sides = ["A"], do_remove_bad_status = False)
                np_amps = rdf_cell.AsNumpy(columns = ["Amplitudes"])["Amplitudes"]
                np_amps = to_real_np(np_amps)
                avg = np.average(np_amps, axis = 0) # get the average of all entries (including all modules/PMT)
                avg = np.delete(avg, np.where(avg == 0.))
                print(cell,row, np_amps.shape, len(avg))

    if test_piece == 3 :
        #get_good_run("2015_12_09", "A13", "EBA03")

        #find_good_runs("2015_12_09")

        rdf = read_files([INPUT_PREFIX+"/"+date+".root" for date in DATES[:1]])
        rdf = select_data(rdf, sides = ["A"], cutflow = True)
        remove_bad_runs(rdf, DATES[:1])


###
###    # convert RDataFrame to pandas.DataFrame
###    if test_piece == 3:
###        this_df = DataFrame(read_files([INPUT_PREFIX+"/"+DATES[0]+".root"]))
###
