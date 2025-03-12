from utils import *
from tid import tid_with_error
import os

# r coordinates of the rows, starting from the bottom edge of row1 to top edge of row11
r_rows = [2300., 2400., 2500., # row 1-3 with height of 100
          2600., 2730., 2860., # row 4-6 with height of 130
          2990., 3140., 3290., # row 7-9 with height of 150
          3440., 3630., 3820., # row 10-11 with a height of 190
          ]

# the central r coordinate of each row
r_rows_central = [2350., 2450., 2550.,
                  2665., 2795., 2925.,
                  3065., 3215., 3365.,
                  3535., 3725.,
                  ]

def get_cell_row_coordinate(cell, row, side = 0) :
    """
    This function gets the coordinates of a cell and row from the text from data/tile_coordinate.txt provided by Sasha.
    side: A: 0, C: 1
    A is the pos eta side
    """

    # to-do:
    # - D0 is symmetric around eta=0

    # protection in case requested row is not present in the cell - otherwise wrong numbers will be returned
    if not row in CELL_TILE_MAPPING[cell]['Rows'] :
        exit("Row %i is not in cell %s" %(row, cell))

    # section == 1 if barrel, 2 if extended barrel
    # in CELL_TILE_MAPPING LB_EB==0 if LB, 1 if EB
    section = CELL_TILE_MAPPING[cell]["LB_EB"] + 1
    # for transition area section == 3
    if cell == 'D4' or cell == 'C10' or cell[0] == 'E' :
        section = 3

    sample = 0
    if cell[0] == 'A' :
        sample = 0
    elif cell[0] == 'B' or cell[0] == 'C' :
        sample = 1
    elif cell[0] == 'D' :
        sample = 2
    elif cell[0] == 'E' :
        sample = 3
    else :
        exit("Wrong cell sample",cell[0])

    if sample != 2 :
        tower = int(cell[1:]) - 1
    else :
        # for D cells, the tower number is different: D0 -> 0, D1 -> 2, D2 -> 4, D4 -> 8 etc...
        # also D0 is
        tower = int(cell[1:]) * 2

    ### compose the cell index following the format in the tile_coordinate.txt file
    cell_index = "(%i, %i, %i, %i)" % (section, 1, tower, sample)

    cell_row_coordinates_str = ''
    start_counting = False
    count_row = 0
    target_row_count = row - CELL_TILE_MAPPING[cell]['Rows'][0] + 1
    # for EB (section == 2) and the transition area (section == 3), needs to take into account the asymmetry.
    # the format the coordinates are stored is also different.
    # instead of differently for pos/neg eta, they are all under the same bulk.
    # the first N (N=number of rows in the cell) is for pos ete, the rest N rows are for neg eta
    # so for neg eta, need to add N
    if section > 1 and side == 1 :
        target_row_count += len(CELL_TILE_MAPPING[cell]['Rows'])
    f = open(os.environ['TILE_ANALYSIS_PATH'] + '/data/tile_coordinate.txt', 'r')
    for l in f.readlines() :
        l = l.strip()
        if l == '' : continue
        if l.find(cell_index) != -1 : # l.startswith('****') and l.split(':')[1].strip() == cell_index :
            start_counting = True
            continue
        if start_counting and (not l.startswith('****')) and (not l.startswith('>>')):
            count_row += 1

        if count_row == target_row_count :
            print(l)
            cell_row_coordinates_str = l
            break

    cell_row_coordinates = list(map(float, cell_row_coordinates_str.split(" ")))
    if section > 1 and side == 1 : # this only needs to be done for section > 1. for section == 1, A/C sides are symmetric and the pos side coordinates is retrieved by default
        z1 = abs(cell_row_coordinates[3])
        z2 = abs(cell_row_coordinates[2])
        cell_row_coordinates[2] = z1
        cell_row_coordinates[3] = z2


    return tuple(cell_row_coordinates)


def z_lb() :
    return 0., 2802.54

def z_eb(side) :
    if side == 0 :
        return 3574.50,6130.00
    else :
        return 3564.50,6120.00

def tmp(first_cell, last_cell) :
    """
    This function 
    """
    # find the first and last z and r coordinate
    ra, rb, za, zb = get_tile_coordinate(first_cell, self.row_index, self.side)
    r_1 = ra
    r_n = rb
    z_1 = za
    ra, rb, za, zb = get_tile_coordinate(last_cell, self.row_index, self.side)
    z_n = zb

    gap = (z_n - z_1)/self.ntiles

    start_with_tile = True
    if start_with_tile :
        coordinates = np.array(range(self.ntiles)) * gap
    else :
        (np.array(range(self.ntiles)) + 1.) * gap




def coordinates_to_tids(r, z_coordinates) :
    """
    take the r and the array of z_coordinates for a row of tiles and converts to a list of TID (total ionising dose)
    """
    tid_with_error_list = []
    for z in z_coordinates :
        tid_with_error_list.append(tid_with_error(r, z))

    tids = []
    tid_errs = []

    for te in tid_with_error_list :
        tids.append(te[0])
        tid_errs.append(te[1])

    tids = np.array(tids)
    tid_errs = np.array(tid_errs)

    return tids, tid_errs



def get_tile_coordinates(row, lb_eb = "") :
    """
    this returns the tile coordinates for a given row
    can choose to do this for only lb or eb or both
    """
    r = r_rows_central[row.row_index - 1]

    z_coordinates = np.array([])
    # need to calcualte the coordinates for LB and EB separately due to the transition area
    if lb_eb == "LB" or lb_eb == "" :
        # find the coordinates for LB
        ntiles = row.__lb_eb_splitting__
        z1, zn = z_lb()

        gap = 0
        shift = 0
        ### boundary conditions
        ###### to-do: gap can/should be constant!!!
        if (row.side == 0 and row.row_index%2 == 1) or (row.side == 1 and row.row_index%2 == 0) :
            gap = (zn - z1)/(float(ntiles - 1) + 0.25)
            shift = 0.25*gap

        if (row.side == 0 and row.row_index%2 == 0) or (row.side == 1 and row.row_index%2 == 1) :
            gap = (zn - z1)/(float(ntiles) + 0.25)
            shift = 0.75*gap

        this_coords = np.array(range(ntiles)) * gap
        this_coords = this_coords + shift

        z_coordinates = np.concatenate((z_coordinates, this_coords))

    if lb_eb == "EB" or lb_eb == "" :
        # find the coordinates for EB
        ntiles = row.ntiles - row.__lb_eb_splitting__

        z1, zn = z_eb(row.side)
        gap = (zn - z1)/(float(ntiles) - 0.5) #### or - 0.25???? to-do...
        shift = 0.
        if row.row_index%2 == 1 : #####  (row.side == 0 and row.row_index%2 == 1) or (row.side == 1 and row.row_index%2 == 0) : #### check how EB are symmetric against eta=0
            shift = 0.5*gap #### or 0.75
        if row.row_index%2 == 0 : #####  (row.side == 0 and row.row_index%2 == 0) or (row.side == 1 and row.row_index%2 == 1) :
            shift = 0. #### or 0.25*gap

        this_coords = np.array(range(ntiles)) * gap
        this_coords = this_coords + z1 # EB starts with z1
        this_coords = this_coords + shift

        z_coordinates = np.concatenate((z_coordinates, this_coords))

    return r, z_coordinates
