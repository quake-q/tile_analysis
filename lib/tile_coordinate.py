from utils import *
import os

def get_tile_coordinate(cell, row, side = 0) :
    """
    side: A: 0, C: 1
    A is the pos eta side
    """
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

        # now I need to convert cell_row_coordinates_str into usable numbers
        # take the max z and min z and get the number of tiles
        # partition the z range averagely according to the number of tiles in the row
        # need to also calculate the corresponding r!!!
        # T = sqrt(x^2 + y^2)
        # T = sqrt(r^2 - z^2)
        # r_n = sqrt(z_n^2 + T^2)

        # to-do:
        # - need special treatment for neg eta: flip the sign and flip the order of the two z coordinates
        # - D0 is symmetric around eta=0
