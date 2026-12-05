
# - - - Single stranded DNA - - - #

import TM_CORE as tm
file_topology = "test_data/LANAC.pdb"
file_trajectory = "test_data/LANAC.pdb"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv.csv") 

# params = [x_major, x_minor, y_major, y_minor, vmin, vmax, residues, cmap, aspect]
params = [20, 10, 5, 1, 0, 35, 78, 4, 0]
tm.matrix2map (tm.csv2matrix("test_outputs/output_csv.csv"), 
               "test_outputs/single_stranded_dna", "title", params)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - Double stranded DNA - - - #

import TM_CORE as tm
file_topology = "test_data/o01_af_m2_npt.gro"
file_trajectory = "test_data/o01_af_m2.xtc"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv.csv") 

params = [40, 20, 5, 1, 0, 35, 40, 2, 0]
tm.matrix2map (tm.csv2matrix("test_outputs/output_csv.csv"), 
               "test_outputs/double_stranded_dna", "title", params)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - Four frame simulation for validation - - - #

import TM_CORE as tm
file_topology = "test_data/DNA_four_frames.pdb"
file_trajectory = "test_data/DNA_four_frames.pdb"
csv_savename = "test_outputs/four_frame_validation.csv"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                csv_savename) 

matrix = tm.csv2matrix(csv_savename) # This matrix variable can me explored to
# validate that the first column (frame=1) is empty, and calculation starts
# with the second column (time=2) and it has three more columns for times 2,3,4

# params = [x_major, x_minor, y_major, y_minor, vmin, vmax, residues, cmap, aspect]
params = [2, 1, 5, 1, 0, 7, 78, 0, 0]
tm.matrix2map (matrix, "test_outputs/four_frame_validation", "title", params)

# Trajektorija od 78 residue-a i 4 framea. Očekujemo mapu s tri frame-a, jer
# se prvi koristi kao referenca i ne prikazuje. Dakle očekujemo vremena 2,3,4.

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - Single-chain protein - - - #

import TM_CORE as tm
file_topology = "test_data/test_protein.pdb"
file_trajectory = "test_data/test_protein.pdb"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "protein",
                "test_outputs/protein-test.csv") 

matrix = tm.csv2matrix("test_outputs/protein-test.csv")

params = [20, 10, 5, 1, 0, 5, 60, 0, 0]
tm.matrix2map (matrix, "test_outputs/singe_chain_protein", "title", params)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - A very large system with > 10 chains of DNA - - - #

import TM_CORE as tm
file_topology = "test_data/PROD_replica.gro"
file_trajectory = "test_data/PROD_replica_skip100.xtc"
stride = 1


tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv.csv") 

# params = [x_major, x_minor, y_major, y_minor, vmin, vmax, residues, cmap, aspect]
params = [50, 25, 50, 25, 0, 70, 450, 2, 0]
tm.matrix2map (tm.csv2matrix("test_outputs/output_csv.csv"),
               "test_outputs/very_large_dna_system", "title", params)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - An average trajectory map of three DNA simulations - - - #

import TM_CORE as tm
file_topology = "test_data/op_30223_MD_output/op_30223_m0_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m0.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg1A.csv") 

matrix_1 = tm.csv2matrix("test_outputs/output_csv_avg1A.csv")


file_topology = "test_data/op_30223_MD_output/op_30223_m1_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m1.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg2A.csv") 

matrix_2 = tm.csv2matrix("test_outputs/output_csv_avg2A.csv")


file_topology = "test_data/op_30223_MD_output/op_30223_m2_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m2.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg3A.csv") 

matrix_3 = tm.csv2matrix("test_outputs/output_csv_avg3A.csv")


avg_matrix = tm.matrix_average(matrix_1, matrix_2, matrix_3)

params = [20, 5, 5, 1, 0, 10, 40, 2, 0]
tm.matrix2map (avg_matrix, "test_outputs/average_of_3_dna", "title", params)


###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - A difference map of two averages of 3 simulations for double stranded DNA - - - #
#
# Structure "30223" was ran with 3 different models (m0, m1, m2).
# Structure "30671" was ran with 3 different models (m0, m1, m2).
# The average shift of 30223 was calculated as the average of m0, m1, m2
# Same for 30671
# The difference of averages 30223 - 30671 is shown witha a difference map.

import TM_CORE as tm
file_topology = "test_data/op_30223_MD_output/op_30223_m0_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m0.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg1A.csv") 

matrix_1A = tm.csv2matrix("test_outputs/output_csv_avg1A.csv")


file_topology = "test_data/op_30223_MD_output/op_30223_m1_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m1.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg2A.csv") 

matrix_2A = tm.csv2matrix("test_outputs/output_csv_avg2A.csv")


file_topology = "test_data/op_30223_MD_output/op_30223_m2_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m2.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg3A.csv") 

matrix_3A = tm.csv2matrix("test_outputs/output_csv_avg3A.csv")


avg_matrix_30223 = tm.matrix_average(matrix_1A, matrix_2A, matrix_3A)



file_topology = "test_data/op_30671_MD_output/op_30671_m0_npt.gro"
file_trajectory = "test_data/op_30671_MD_output/op_30671_m0.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg1B.csv") 

matrix_1B = tm.csv2matrix("test_outputs/output_csv_avg1B.csv")


file_topology = "test_data/op_30671_MD_output/op_30671_m1_npt.gro"
file_trajectory = "test_data/op_30671_MD_output/op_30671_m1.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg2B.csv") 

matrix_2B = tm.csv2matrix("test_outputs/output_csv_avg2B.csv")


file_topology = "test_data/op_30671_MD_output/op_30671_m2_npt.gro"
file_trajectory = "test_data/op_30671_MD_output/op_30671_m2.xtc"
stride = 2

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg3B.csv") 

matrix_3B = tm.csv2matrix("test_outputs/output_csv_avg3B.csv")


avg_matrix_30671 = tm.matrix_average(matrix_1B, matrix_2B, matrix_3B)



diff_matrix = tm.matrix_diff(avg_matrix_30223, avg_matrix_30671)


params = [20, 5, 5, 1, -5, 5, 40, 3, 0]
tm.matrix2map (diff_matrix, "test_outputs/diff_map_3_avg", "title", params)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - Shift graph from a simple protein simulation - - - #

import TM_CORE as tm
file_topology = "test_data/test_protein.pdb"
file_trajectory = "test_data/test_protein.pdb"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "protein",
                "test_outputs/protein-test.csv") 

matrix = tm.csv2matrix("test_outputs/protein-test.csv")

shift_data = tm.matrix2shift (matrix, [46,48,0,51])

tm.shift2graph (shift_data, "test_outputs/shift_graph",
            "Shift graph residues 46-47", "res 46-47", [0,2,0.5,0.1], [0,50,5,1], 3, "darkorchid")

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

# - - - Shift graph of a difference between two simulations - - - #

import TM_CORE as tm
file_topology = "test_data/op_30223_MD_output/op_30223_m0_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m0.xtc"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg1A.csv") 

matrix_1A = tm.csv2matrix("test_outputs/output_csv_avg1A.csv")


file_topology = "test_data/op_30223_MD_output/op_30223_m1_npt.gro"
file_trajectory = "test_data/op_30223_MD_output/op_30223_m1.xtc"
stride = 1

tm.traj2pdb2csv(file_topology, 
                file_trajectory, 
                stride,
                "dna",
                "test_outputs/output_csv_avg2A.csv") 

matrix_2A = tm.csv2matrix("test_outputs/output_csv_avg2A.csv")

tm.shift2graph (tm.matrix2shift(tm.matrix_diff(matrix_1A, matrix_2A), [29,35,0,500]),
            "test_outputs/shift_graph",
            "Shift graph residues 29-34 for a difference of model0 - model1",
            "res 29-34", [-2,3,1,0.2], [0,500,50,10], 15, "darkorchid")

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################