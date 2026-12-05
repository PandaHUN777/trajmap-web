''' TrajMap_v_f1 ##### Matej Kožić | mkozic@chem.pmf.hr | 2022.11.25 15:00
MatejKozic, 2023.03.11
MatejKozic, 2026.11.15 - Za E-COM webserver za NAR Webserver issue, bože pomozi '''

''' Created with MDTRAJ
@article{McGibbon2015MDTraj,
    title = {MDTraj: A Modern Open Library for the Analysis of
    Molecular Dynamics Trajectories},
    author = {McGibbon, Robert T. and Beauchamp, Kyle A. and Harrigan,
    Matthew P. and Klein, Christoph and Swails, Jason M. and
    Hern{\'a}ndez, Carlos X.  and Schwantes, Christian R. and Wang,
    Lee-Ping and Lane, Thomas J. and Pande, Vijay S.},
    journal = {Biophysical Journal},
    volume = {109},
    number = {8},
    pages = {1528 -- 1532},
    year = {2015},
    doi = {10.1016/j.bpj.2015.08.015}
} '''

import mdtraj as mdt
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator)
import matplotlib.colors as mcolors
import matplotlib as mpl

###############################################################################
#:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::#
###############################################################################

#-----------------------------------#
#                                   #
#---  F  U  N  C  T  I  O  N  S  ---#
#                                   #
#-----------------------------------#

def traj2pdb2csv (topology, trajectories, stride, protein_or_dna, savename):
    
    # --- The main preprocessing engine. Creates a .csv of shifts from simualtion files ---
    #       Previously traj2pdb and then separately pdb2csv, now in one preprocessing function
    #       The function saves a temporary "traj2pdb_output.pdb" in its directory (./) that
    #       represents the aligned trajectory processed with MDTraj
    #       All first-line trajectory and topology handling is done by MDTraj.
    #       Input it accepts are everything MDTraj accepts, mostly including the most common
    #       molecular dynamics files such as: .xtc + .gro/.tpr, .pdb trajectories, AMBER files etc.
    #       The intermediary trajectory file "traj2pdb_outout.pdb" can be visualized to see the
    #       aligned trajectories that are used for the creation of the map.
    #
    # INPUTS:
    #   topology: string, a path to a topology file (.gro, .tpr, .pdb, AMBER files...)
    #   trajectories: string, a path to the trajectories file (.xtc, .pdb, AMBER Files...)
    #   stride: integer, number of frames the preprocessor will skip.
    #       e.g. for a 1000 frame trajectory stride 5 outputs every 5th frame for a total of 200 frames
    #       Stride 1 outputs the same nubmer of frames as was inputted.
    #   protein_or_dna: a string, either "protein" or "DNA" to choose what type of map will be created.
    #       protein_or_dna("protein", "DNA")
    #   savename: The path to which the output .csv will be saved.
    #
    # OUTPUTS: Saves a .csv that represents all calculated shifts to "savename" path.
    #
    # USAGE: traj2pdb2csv("my_topology.gro", "my_trajectory.xtc", 10, "DNA", "my_output_csv.csv")
    #
    # END

    print("Loading the trajectory file...")
    load_traj = mdt.load(trajectories,top = topology, stride = stride)
    print(load_traj)
    print("Selecting the backbone...")
    
    # Error handling za protein/dna odabir je: "nemoj fulati" 
    # Overflow error znaci da je vjerojatno kriva protein/dna varijabla
    if protein_or_dna == "protein":
        select = load_traj.topology.select("backbone")
        load_traj = load_traj.atom_slice(select)
        
    # Standard DNA residue names only. Number of residues is number of all base pairs.
    elif protein_or_dna == "dna":
        select = load_traj.topology.select("resname DT or resname DC or resname DA or resname DG" )
        load_traj = load_traj.atom_slice(select)

    print("Aligning...")
    load_traj = load_traj.superpose(load_traj,0)
    print("Saving to ", "traj2pdb_output.pdb")
    load_traj.save_pdb("traj2pdb_output.pdb")
    
    # Ekstrahiranje parametara iz trajektorija
    residues = load_traj.n_residues
    number_of_frames = load_traj.time
    print (residues, number_of_frames)
    file = "./traj2pdb_output.pdb"
    
    # Main engine, differently handles protein and DNA trajectories.
    if protein_or_dna == "protein":

        print ("Importing" , file)
        data = pd.DataFrame(open(file), dtype = "string")
        data = data.replace(" A1"," A 1",regex=True)
        data = data.replace(" ",",",regex=True)
        print(".")
        data = data.replace(",,,,,",",",regex=True)
        print("..")
        data = data.replace(",,,,",",",regex=True)
        print("...")
        data = data.replace(",,,",",",regex=True)
        print("....")
        data = data.replace(",,",",",regex=True)
        print(".....")
        print("Finishing import...")
        
        data = data.squeeze()
        data = data.str.split(",", expand = True )
        
        data = data.replace( pd.NA ,"0",regex=True)
        data = data.loc[data[2] != "OXT" ]
        data = data.loc[data[2] != "OT2" ]
        data = data.loc[data[0] != "TER" ]
        data = data.loc[data[0] != "MODEL" ]
        data = data.loc[data[0] != "REMARK" ]
        data = data.loc[data[0] != "CONNECT" ]
        data = data.loc[data[0] != "CONECT" ]
    
        graph_data = pd.DataFrame()
        graph_data_temp = pd.DataFrame()
        limit = len(data)
        concat_counter = 0
        time = 2
        CA = 12
        C = 12
        N = 15
        O = 16
        a = 6
        b = 7 
        c = 8 
        h = 1
        i = int(residues) * 4 + 2
        coords_last = 0
        newchain = False
        
        while i < limit :
            if "ATOM" in data.iloc[i,0]:
                
                residue = data.iloc[i,5]
                print("Calculating: Row: ", i ,"; Timestep: " , time,
                      "; Residue: ", residue, "; File:", file)
                    
                x_i1 = float(data.iloc[i,a]) #N
                y_i1 = float(data.iloc[i,b])
                z_i1 = float(data.iloc[i,c])
                
                x_i2 = float(data.iloc[i+1,a]) #CA
                y_i2 = float(data.iloc[i+1,b])
                z_i2 = float(data.iloc[i+1,c])
                
                x_i3 = float(data.iloc[i+2,a]) #C
                y_i3 = float(data.iloc[i+2,b])
                z_i3 = float(data.iloc[i+2,c])
                
                x_i4 = float(data.iloc[i+3,a]) #O
                y_i4 = float(data.iloc[i+3,b])
                z_i4 = float(data.iloc[i+3,c])
            
                x_h1 = float(data.iloc[h,a])
                y_h1 = float(data.iloc[h,b])
                z_h1 = float(data.iloc[h,c])
                
                x_h2 = float(data.iloc[h+1,a])
                y_h2 = float(data.iloc[h+1,b])
                z_h2 = float(data.iloc[h+1,c])
                
                x_h3 = float(data.iloc[h+2,a])
                y_h3 = float(data.iloc[h+2,b])
                z_h3 = float(data.iloc[h+2,c])
                
                x_h4 = float(data.iloc[h+3,a])
                y_h4 = float(data.iloc[h+3,b])
                z_h4 = float(data.iloc[h+3,c])
                
                x_cm_i = (x_i1*N + x_i2*CA + x_i3*C + x_i4*O) / (O+N+CA+C)
                y_cm_i = (y_i1*N + y_i2*CA + y_i3*C + y_i4*O) / (O+N+CA+C)
                z_cm_i = (z_i1*N + z_i2*CA + z_i3*C + z_i4*O) / (O+N+CA+C)
                
                x_cm_h = (x_h1*N + x_h2*CA + x_h3*C + x_h4*O) / (O+N+CA+C) 
                y_cm_h = (y_h1*N + y_h2*CA + y_h3*C + y_h4*O) / (O+N+CA+C)
                z_cm_h = (z_h1*N + z_h2*CA + z_h3*C + z_h4*O) / (O+N+CA+C)
            
                value =  ( ((x_cm_i - x_cm_h )**2 +
                            (y_cm_i - y_cm_h)**2 + 
                            (z_cm_i - z_cm_h)**2 ) )**(1/2)  
                h += 4
                i += 4
    
                coords= pd.DataFrame([residue, time, value])
                coords = coords.transpose()
                
                if int(residue) ==  1 and newchain == False:
                    newchain = True     

                else:
                    if int(coords.iloc[0,0]) < int(coords_last.iloc[0,0]):
                        coords.iloc[0,0] = str(int(coords_last.iloc[0,0]) + 1)
                        newchain = True          
                        
                coords_last = coords.copy()
                
                graph_data_temp = pd.concat([graph_data_temp,coords],axis=0,join="outer")

                if concat_counter == 5:
                    graph_data = pd.concat([graph_data,graph_data_temp],axis=0,join="outer")
                    graph_data_temp = pd.DataFrame()
                    concat_counter = 0
            
            elif "END" in str(data.iloc[i,0]) :
                print("---------Finished step ", time, "----------")
                time += 1
                i += 1
                h = 1
                concat_counter += 1      
                newchain = False

        graph_data = pd.concat([graph_data,graph_data_temp],axis=0,join="outer")  
        max_resid = int(max(np.array(graph_data[0], dtype = "int")))
        time = graph_data.iloc[len(graph_data)-10,1]
        mdtraj_time = load_traj.n_frames # Time measurmenet from MDTraj originally uploaded trajectory

        
        # Checkpoint, if our calcualted "time" matched "mdtraj_time", its a good sign.
        print (time, mdtraj_time)
        if time != mdtraj_time:
            raise ValueError("Number of frames mismatch!")
        
        graph_data = graph_data.set_index(np.arange(0, 
                                         len(graph_data), step = 1))
        matrix = pd.DataFrame(data=None, 
                              columns = np.arange(1, int(time)+1, 1), 
                              index = np.arange(1,max_resid+1,1))
        k = 0                     
        while k < len(graph_data) :
            x = int(graph_data.iloc[k,0])
            y = int(graph_data.iloc[k,1])
            z = float(graph_data.iloc[k,2])
            matrix.loc[x,y] = z
            print("Transcribing row ", k, "of", file)
            k += 1
        
        matrix.to_csv(savename, index = False)
        
        print("Saved coordinates from pdb to: ",savename)
        
    elif protein_or_dna == "dna":
        
        print ("Importing" , file)
        data = pd.DataFrame(open(file), dtype = "string")
        data = data.replace(" A1"," A 1",regex=True)
        data = data.replace(" ",",",regex=True)
        print(".")
        data = data.replace(",,,,,",",",regex=True)
        print("..")
        data = data.replace(",,,,",",",regex=True)
        print("...")
        data = data.replace(",,,",",",regex=True)
        print("....")
        data = data.replace(",,",",",regex=True)
        print(".....")
        print("Finishing import...")
        
        data = data.squeeze()
        data = data.str.split(",", expand = True )
        
        data = data.replace( pd.NA ,"0",regex=True)
        data = data.loc[data[2] != "OXT" ]
        data = data.loc[data[2] != "OT2" ]
        data = data.loc[data[0] != "TER" ]
        data = data.loc[data[0] != "MODEL" ]
        data = data.loc[data[0] != "REMARK" ]
        data = data.loc[data[0] != "CONNECT" ]
        data = data.loc[data[0] != "CONECT" ]
        data = data.loc[data[0] != "CRYTS1" ]
        
        char_to_remove = "'"
        mask = data.map(lambda x: char_to_remove in str(x)).any(axis=1)
        data = data[~mask]
        
        char_to_remove = "H"
        mask = data.map(lambda x: char_to_remove in str(x)).any(axis=1)
        data = data[~mask]
        
        char_to_remove = "P"
        mask = data.map(lambda x: char_to_remove in str(x)).any(axis=1)
        data = data[~mask]
        
        char_to_remove = "NA"
        mask = data.map(lambda x: char_to_remove in str(x)).any(axis=1)
        data = data[~mask]
        
        # Defines the index with which the frame ends, which defines the
        # step size.
        stepfinder = 0
        currentline = ""
        while "END" not in currentline : 
            currentline = data.iloc[stepfinder,0]
            stepfinder += 1
        
        graph_data = pd.DataFrame()
        graph_data_temp = pd.DataFrame()
        limit = len(data)
        concat_counter = 0
        time = 2
        # Time is tracked independently of all calculations and is just added
        # to the final dataframe alongside coordinates. It is initialized as
        # value "2" because the calculations start with the second frame,
        # because first one is used as a reference. So the first value will
        # be the difference of frame 2 from frame 1. We also initialize it as
        # 2 because of one-based-indexing that we want the map to have, instead
        # of zero-based-indexing.
        CA =12
        C = 12
        N = 14
        O = 16
        a = 6
        b = 7 
        c = 8
        # Value "h" is the reference index for the first reference frame.
        # Value "i" is the serial sequential index for every other frame
        # that increments up to the limit of the dataframe. Value "i" is 
        # initialized as "stepfinder", which is the index of the first residue
        # of the second frame.
        h = 0
        i = stepfinder
        coords_last = 0
        newchain = False
        
        # Checkpoint
        framenum = (limit - stepfinder) / (stepfinder )
        number_of_frames = load_traj.n_frames ; print(number_of_frames, framenum)

        while i < limit :
            if "ATOM" in data.iloc[i,0]:
                
                residue = data.iloc[i,5]
                print("Calculating: Row: ", i ,"; Timestep: " , time,
                      "; Residue: ", residue, "; File:", file)
                
                # Handling for the four different types of DNA residues
                # DA, DT, DC, DG
                restype = data.iloc[i,3]
                
                if "DA" in restype:
                    
                    ### i ###
                    
                    x_i_0 = float(data.iloc[i+0,a]) # N9
                    y_i_0 = float(data.iloc[i+0,b])
                    z_i_0 = float(data.iloc[i+0,c])
                    
                    x_i_1 = float(data.iloc[i+1,a]) # C8
                    y_i_1 = float(data.iloc[i+1,b])
                    z_i_1 = float(data.iloc[i+1,c])
                    
                    x_i_2 = float(data.iloc[i+2,a]) # N7
                    y_i_2 = float(data.iloc[i+2,b])
                    z_i_2 = float(data.iloc[i+2,c])
                    
                    x_i_3 = float(data.iloc[i+3,a]) # C5
                    y_i_3 = float(data.iloc[i+3,b])
                    z_i_3 = float(data.iloc[i+3,c])
                    
                    x_i_4 = float(data.iloc[i+4,a]) # C6
                    y_i_4 = float(data.iloc[i+4,b])
                    z_i_4 = float(data.iloc[i+4,c])
                    
                    x_i_5 = float(data.iloc[i+5,a]) # N6
                    y_i_5 = float(data.iloc[i+5,b])
                    z_i_5 = float(data.iloc[i+5,c])
                    
                    x_i_6 = float(data.iloc[i+6,a]) # N1
                    y_i_6 = float(data.iloc[i+6,b])
                    z_i_6 = float(data.iloc[i+6,c])
                    
                    x_i_7 = float(data.iloc[i+7,a]) # C2 
                    y_i_7 = float(data.iloc[i+7,b])
                    z_i_7 = float(data.iloc[i+7,c])
                    
                    x_i_8 = float(data.iloc[i+8,a]) # N3
                    y_i_8 = float(data.iloc[i+8,b])
                    z_i_8 = float(data.iloc[i+8,c])
                    
                    x_i_9 = float(data.iloc[i+9,a]) # C4
                    y_i_9 = float(data.iloc[i+9,b])
                    z_i_9 = float(data.iloc[i+9,c])
                    
                    ### h ###
                    
                    x_h_0 = float(data.iloc[h+0,a])
                    y_h_0 = float(data.iloc[h+0,b])
                    z_h_0 = float(data.iloc[h+0,c])
                    
                    x_h_1 = float(data.iloc[h+1,a])
                    y_h_1 = float(data.iloc[h+1,b])
                    z_h_1 = float(data.iloc[h+1,c])
                    
                    x_h_2 = float(data.iloc[h+2,a])
                    y_h_2 = float(data.iloc[h+2,b])
                    z_h_2 = float(data.iloc[h+2,c])
                    
                    x_h_3 = float(data.iloc[h+3,a])
                    y_h_3 = float(data.iloc[h+3,b])
                    z_h_3 = float(data.iloc[h+3,c])
                    
                    x_h_4 = float(data.iloc[h+4,a])
                    y_h_4 = float(data.iloc[h+4,b])
                    z_h_4 = float(data.iloc[h+4,c])
                    
                    x_h_5 = float(data.iloc[h+5,a])
                    y_h_5 = float(data.iloc[h+5,b])
                    z_h_5 = float(data.iloc[h+5,c])
                    
                    x_h_6 = float(data.iloc[h+6,a])
                    y_h_6 = float(data.iloc[h+6,b])
                    z_h_6 = float(data.iloc[h+6,c])
                    
                    x_h_7 = float(data.iloc[h+7,a])
                    y_h_7 = float(data.iloc[h+7,b])
                    z_h_7 = float(data.iloc[h+7,c])
                    
                    x_h_8 = float(data.iloc[h+8,a])
                    y_h_8 = float(data.iloc[h+8,b])
                    z_h_8 = float(data.iloc[h+8,c])
                    
                    x_h_9 = float(data.iloc[h+9,a])
                    y_h_9 = float(data.iloc[h+9,b])
                    z_h_9 = float(data.iloc[h+9,c])
                    
                    x_cm_i = ( x_i_0*N + x_i_1*C +x_i_2*N +
                               x_i_3*C + x_i_4*C +x_i_5*N +
                               x_i_6*N + x_i_7*C +x_i_8*N +
                               x_i_9*C ) / ( 5*N + 5*C)
                    
                    y_cm_i = ( y_i_0*N + y_i_1*C +y_i_2*N +
                               y_i_3*C + y_i_4*C +y_i_5*N +
                               y_i_6*N + y_i_7*C +y_i_8*N +
                               y_i_9*C ) / ( 5*N + 5*C)
                    
                    z_cm_i = ( z_i_0*N + z_i_1*C +z_i_2*N +
                               z_i_3*C + z_i_4*C +z_i_5*N +
                               z_i_6*N + z_i_7*C +z_i_8*N +
                               z_i_9*C ) / ( 5*N + 5*C)
                    
                    
                    x_cm_h = ( x_h_0*N + x_h_1*C +x_h_2*N +
                               x_h_3*C + x_h_4*C +x_h_5*N +
                               x_h_6*N + x_h_7*C +x_h_8*N +
                               x_h_9*C ) / ( 5*N + 5*C)
                    
                    y_cm_h = ( y_h_0*N + y_h_1*C +y_h_2*N +
                               y_h_3*C + y_h_4*C +y_h_5*N +
                               y_h_6*N + y_h_7*C +y_h_8*N +
                               y_h_9*C ) / ( 5*N + 5*C)
                    
                    z_cm_h = ( z_h_0*N + z_h_1*C +z_h_2*N +
                               z_h_3*C + z_h_4*C +z_h_5*N +
                               z_h_6*N + z_h_7*C +z_h_8*N +
                               z_h_9*C ) / ( 5*N + 5*C)
                                  
                    value =  ( ( ( x_cm_i - x_cm_h )**2 +
                                 (y_cm_i - y_cm_h)**2 + 
                                 (z_cm_i - z_cm_h)**2 ) )**(1/2) 
                 
                    h = h + 10
                    i = i + 10
                    
                elif "DT" in restype:
                    
                    ### i ###
                    
                    x_i_0 = float(data.iloc[i+0,a]) # N1
                    y_i_0 = float(data.iloc[i+0,b])
                    z_i_0 = float(data.iloc[i+0,c])
                    
                    x_i_1 = float(data.iloc[i+1,a]) # C6
                    y_i_1 = float(data.iloc[i+1,b])
                    z_i_1 = float(data.iloc[i+1,c])
                    
                    x_i_2 = float(data.iloc[i+2,a]) # C5
                    y_i_2 = float(data.iloc[i+2,b])
                    z_i_2 = float(data.iloc[i+2,c])
                    
                    x_i_3 = float(data.iloc[i+3,a]) # C7
                    y_i_3 = float(data.iloc[i+3,b])
                    z_i_3 = float(data.iloc[i+3,c])
                    
                    x_i_4 = float(data.iloc[i+4,a]) # C4
                    y_i_4 = float(data.iloc[i+4,b])
                    z_i_4 = float(data.iloc[i+4,c])
                    
                    x_i_5 = float(data.iloc[i+5,a]) # O4
                    y_i_5 = float(data.iloc[i+5,b])
                    z_i_5 = float(data.iloc[i+5,c])
                    
                    x_i_6 = float(data.iloc[i+6,a]) # N3
                    y_i_6 = float(data.iloc[i+6,b])
                    z_i_6 = float(data.iloc[i+6,c])
                    
                    x_i_7 = float(data.iloc[i+7,a]) # C2 
                    y_i_7 = float(data.iloc[i+7,b])
                    z_i_7 = float(data.iloc[i+7,c])
                    
                    x_i_8 = float(data.iloc[i+8,a]) # O2
                    y_i_8 = float(data.iloc[i+8,b])
                    z_i_8 = float(data.iloc[i+8,c])                   
                    
                    ### h ###
                    
                    x_h_0 = float(data.iloc[h+0,a])
                    y_h_0 = float(data.iloc[h+0,b])
                    z_h_0 = float(data.iloc[h+0,c])
                    
                    x_h_1 = float(data.iloc[h+1,a])
                    y_h_1 = float(data.iloc[h+1,b])
                    z_h_1 = float(data.iloc[h+1,c])
                    
                    x_h_2 = float(data.iloc[h+2,a])
                    y_h_2 = float(data.iloc[h+2,b])
                    z_h_2 = float(data.iloc[h+2,c])
                    
                    x_h_3 = float(data.iloc[h+3,a])
                    y_h_3 = float(data.iloc[h+3,b])
                    z_h_3 = float(data.iloc[h+3,c])
                    
                    x_h_4 = float(data.iloc[h+4,a])
                    y_h_4 = float(data.iloc[h+4,b])
                    z_h_4 = float(data.iloc[h+4,c])
                    
                    x_h_5 = float(data.iloc[h+5,a])
                    y_h_5 = float(data.iloc[h+5,b])
                    z_h_5 = float(data.iloc[h+5,c])
                    
                    x_h_6 = float(data.iloc[h+6,a])
                    y_h_6 = float(data.iloc[h+6,b])
                    z_h_6 = float(data.iloc[h+6,c])
                    
                    x_h_7 = float(data.iloc[h+7,a])
                    y_h_7 = float(data.iloc[h+7,b])
                    z_h_7 = float(data.iloc[h+7,c])
                    
                    x_h_8 = float(data.iloc[h+8,a])
                    y_h_8 = float(data.iloc[h+8,b])
                    z_h_8 = float(data.iloc[h+8,c])
                    
                    x_cm_i = ( x_i_0*N + x_i_1*C +x_i_2*C +
                               x_i_3*C + x_i_4*C +x_i_5*O +
                               x_i_6*N + x_i_7*C +x_i_8*O
                               ) / ( 2*N + 5*C + 2*O)
                    
                    y_cm_i = ( y_i_0*N + y_i_1*C +y_i_2*C +
                               y_i_3*C + y_i_4*C +y_i_5*O +
                               y_i_6*N + y_i_7*C +y_i_8*O
                               ) / ( 2*N + 5*C + 2*O)
                    
                    z_cm_i = ( z_i_0*N + z_i_1*C +z_i_2*C +
                               z_i_3*C + z_i_4*C +z_i_5*O +
                               z_i_6*N + z_i_7*C +z_i_8*O
                               ) / ( 2*N + 5*C + 2*O)
                   
                    x_cm_h = ( x_h_0*N + x_h_1*C +x_h_2*C +
                               x_h_3*C + x_h_4*C +x_h_5*O +
                               x_h_6*N + x_h_7*C +x_h_8*O
                               ) / ( 2*N + 5*C + 2*O)
                    
                    y_cm_h = ( y_h_0*N + y_h_1*C +y_h_2*C +
                               y_h_3*C + y_h_4*C +y_h_5*O +
                               y_h_6*N + y_h_7*C +y_h_8*O
                               ) / ( 2*N + 5*C + 2*O)
                    
                    z_cm_h = ( z_h_0*N + z_h_1*C +z_h_2*C +
                               z_h_3*C + z_h_4*C +z_h_5*O +
                               z_h_6*N + z_h_7*C +z_h_8*O
                               ) / ( 2*N + 5*C + 2*O)
                    
                    value =  ( ( ( x_cm_i - x_cm_h )**2 +
                                 (y_cm_i - y_cm_h)**2 + 
                                 (z_cm_i - z_cm_h)**2 ) )**(1/2) 
                 
                    h = h + 9
                    i = i + 9             
                    
                elif "DC" in restype:
                    
                    ### i ###
                    
                    x_i_0 = float(data.iloc[i+0,a]) # N1
                    y_i_0 = float(data.iloc[i+0,b])
                    z_i_0 = float(data.iloc[i+0,c])
                    
                    x_i_1 = float(data.iloc[i+1,a]) # C6
                    y_i_1 = float(data.iloc[i+1,b])
                    z_i_1 = float(data.iloc[i+1,c])
                    
                    x_i_2 = float(data.iloc[i+2,a]) # C5
                    y_i_2 = float(data.iloc[i+2,b])
                    z_i_2 = float(data.iloc[i+2,c])
                    
                    x_i_3 = float(data.iloc[i+3,a]) # C4
                    y_i_3 = float(data.iloc[i+3,b])
                    z_i_3 = float(data.iloc[i+3,c])
                    
                    x_i_4 = float(data.iloc[i+4,a]) # N4
                    y_i_4 = float(data.iloc[i+4,b])
                    z_i_4 = float(data.iloc[i+4,c])
                    
                    x_i_5 = float(data.iloc[i+5,a]) # N3
                    y_i_5 = float(data.iloc[i+5,b])
                    z_i_5 = float(data.iloc[i+5,c])
                    
                    x_i_6 = float(data.iloc[i+6,a]) # C2
                    y_i_6 = float(data.iloc[i+6,b])
                    z_i_6 = float(data.iloc[i+6,c])
                    
                    x_i_7 = float(data.iloc[i+7,a]) # O2 
                    y_i_7 = float(data.iloc[i+7,b])
                    z_i_7 = float(data.iloc[i+7,c])      
                    
                    ### h ###
                    
                    x_h_0 = float(data.iloc[h+0,a])
                    y_h_0 = float(data.iloc[h+0,b])
                    z_h_0 = float(data.iloc[h+0,c])
                    
                    x_h_1 = float(data.iloc[h+1,a])
                    y_h_1 = float(data.iloc[h+1,b])
                    z_h_1 = float(data.iloc[h+1,c])
                    
                    x_h_2 = float(data.iloc[h+2,a])
                    y_h_2 = float(data.iloc[h+2,b])
                    z_h_2 = float(data.iloc[h+2,c])
                    
                    x_h_3 = float(data.iloc[h+3,a])
                    y_h_3 = float(data.iloc[h+3,b])
                    z_h_3 = float(data.iloc[h+3,c])
                    
                    x_h_4 = float(data.iloc[h+4,a])
                    y_h_4 = float(data.iloc[h+4,b])
                    z_h_4 = float(data.iloc[h+4,c])
                    
                    x_h_5 = float(data.iloc[h+5,a])
                    y_h_5 = float(data.iloc[h+5,b])
                    z_h_5 = float(data.iloc[h+5,c])
                    
                    x_h_6 = float(data.iloc[h+6,a])
                    y_h_6 = float(data.iloc[h+6,b])
                    z_h_6 = float(data.iloc[h+6,c])
                    
                    x_h_7 = float(data.iloc[h+7,a])
                    y_h_7 = float(data.iloc[h+7,b])
                    z_h_7 = float(data.iloc[h+7,c])
                
                
                    x_cm_i = ( x_i_0*N + x_i_1*C + x_i_2*C +
                               x_i_3*C + x_i_4*N + x_i_5*N +
                               x_i_6*C + x_i_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    y_cm_i = ( y_i_0*N + y_i_1*C + y_i_2*C +
                               y_i_3*C + y_i_4*N + y_i_5*N +
                               y_i_6*C + y_i_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    z_cm_i = ( z_i_0*N + z_i_1*C + z_i_2*C +
                               z_i_3*C + z_i_4*N + z_i_5*N +
                               z_i_6*C + z_i_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    x_cm_h = ( x_h_0*N + x_h_1*C + x_h_2*C +
                               x_h_3*C + x_h_4*N + x_h_5*N +
                               x_h_6*C + x_h_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    y_cm_h = ( y_h_0*N + y_h_1*C + y_h_2*C +
                               y_h_3*C + y_h_4*N + y_h_5*N +
                               y_h_6*C + y_h_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    z_cm_h = ( z_h_0*N + z_h_1*C + z_h_2*C +
                               z_h_3*C + z_h_4*N + z_h_5*N +
                               z_h_6*C + z_h_7*O  ) / ( 3*N + 4*C + 1*O)
                    
                    value =  ( ( ( x_cm_i - x_cm_h )**2 +
                                 (y_cm_i - y_cm_h)**2 + 
                                 (z_cm_i - z_cm_h)**2 ) )**(1/2) 
                 
                    h = h + 8
                    i = i + 8
                    
                elif "DG" in restype:
                    
                    ### i ###
                    
                    x_i_0 = float(data.iloc[i+0,a]) # N9
                    y_i_0 = float(data.iloc[i+0,b])
                    z_i_0 = float(data.iloc[i+0,c])
                    
                    x_i_1 = float(data.iloc[i+1,a]) # C8
                    y_i_1 = float(data.iloc[i+1,b])
                    z_i_1 = float(data.iloc[i+1,c])
                    
                    x_i_2 = float(data.iloc[i+2,a]) # N7
                    y_i_2 = float(data.iloc[i+2,b])
                    z_i_2 = float(data.iloc[i+2,c])
                    
                    x_i_3 = float(data.iloc[i+3,a]) # C5
                    y_i_3 = float(data.iloc[i+3,b])
                    z_i_3 = float(data.iloc[i+3,c])
                    
                    x_i_4 = float(data.iloc[i+4,a]) # C6
                    y_i_4 = float(data.iloc[i+4,b])
                    z_i_4 = float(data.iloc[i+4,c])
                    
                    x_i_5 = float(data.iloc[i+5,a]) # O6
                    y_i_5 = float(data.iloc[i+5,b])
                    z_i_5 = float(data.iloc[i+5,c])
                    
                    x_i_6 = float(data.iloc[i+6,a]) # N1
                    y_i_6 = float(data.iloc[i+6,b])
                    z_i_6 = float(data.iloc[i+6,c])
                    
                    x_i_7 = float(data.iloc[i+7,a]) # C2
                    y_i_7 = float(data.iloc[i+7,b])
                    z_i_7 = float(data.iloc[i+7,c])
                    
                    x_i_8 = float(data.iloc[i+8,a]) # N2
                    y_i_8 = float(data.iloc[i+8,b])
                    z_i_8 = float(data.iloc[i+8,c])
                    
                    x_i_9 = float(data.iloc[i+9,a]) # N3
                    y_i_9 = float(data.iloc[i+9,b])
                    z_i_9 = float(data.iloc[i+9,c])
                    
                    x_i_10 = float(data.iloc[i+10,a]) # C4
                    y_i_10 = float(data.iloc[i+10,b])
                    z_i_10 = float(data.iloc[i+10,c])
                    
                    ### h ###
                    
                    x_h_0 = float(data.iloc[h+0,a])
                    y_h_0 = float(data.iloc[h+0,b])
                    z_h_0 = float(data.iloc[h+0,c])
                    
                    x_h_1 = float(data.iloc[h+1,a])
                    y_h_1 = float(data.iloc[h+1,b])
                    z_h_1 = float(data.iloc[h+1,c])
                    
                    x_h_2 = float(data.iloc[h+2,a])
                    y_h_2 = float(data.iloc[h+2,b])
                    z_h_2 = float(data.iloc[h+2,c])
                    
                    x_h_3 = float(data.iloc[h+3,a])
                    y_h_3 = float(data.iloc[h+3,b])
                    z_h_3 = float(data.iloc[h+3,c])
                    
                    x_h_4 = float(data.iloc[h+4,a])
                    y_h_4 = float(data.iloc[h+4,b])
                    z_h_4 = float(data.iloc[h+4,c])
                    
                    x_h_5 = float(data.iloc[h+5,a])
                    y_h_5 = float(data.iloc[h+5,b])
                    z_h_5 = float(data.iloc[h+5,c])
                    
                    x_h_6 = float(data.iloc[h+6,a])
                    y_h_6 = float(data.iloc[h+6,b])
                    z_h_6 = float(data.iloc[h+6,c])
                    
                    x_h_7 = float(data.iloc[h+7,a])
                    y_h_7 = float(data.iloc[h+7,b])
                    z_h_7 = float(data.iloc[h+7,c])
                    
                    x_h_8 = float(data.iloc[h+8,a])
                    y_h_8 = float(data.iloc[h+8,b])
                    z_h_8 = float(data.iloc[h+8,c])
                    
                    x_h_9 = float(data.iloc[h+9,a])
                    y_h_9 = float(data.iloc[h+9,b])
                    z_h_9 = float(data.iloc[h+9,c])
                    
                    x_h_10 = float(data.iloc[h+10,a])
                    y_h_10 = float(data.iloc[h+10,b])
                    z_h_10 = float(data.iloc[h+10,c])
                    
                    x_cm_i = ( x_i_0*N + x_i_1*C +x_i_2*N +
                                 x_i_3*C + x_i_4*C +x_i_5*O +
                                 x_i_6*N + x_i_7*C +x_i_8*N +
                                 x_i_9*N + x_i_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    y_cm_i = ( y_i_0*N + y_i_1*C +y_i_2*N +
                                 y_i_3*C + y_i_4*C +y_i_5*O +
                                 y_i_6*N + y_i_7*C +y_i_8*N +
                                 y_i_9*N + y_i_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    z_cm_i = ( z_i_0*N + z_i_1*C +z_i_2*N +
                                 z_i_3*C + z_i_4*C +z_i_5*O +
                                 z_i_6*N + z_i_7*C +z_i_8*N +
                                 z_i_9*N + z_i_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    x_cm_h = ( x_h_0*N + x_h_1*C +x_h_2*N +
                                 x_h_3*C + x_h_4*C +x_h_5*O +
                                 x_h_6*N + x_h_7*C +x_h_8*N +
                                 x_h_9*N + x_h_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    y_cm_h = ( y_h_0*N + y_h_1*C +y_h_2*N +
                                 y_h_3*C + y_h_4*C +y_h_5*O +
                                 y_h_6*N + y_h_7*C +y_h_8*N +
                                 y_h_9*N + y_h_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    z_cm_h = ( z_h_0*N + z_h_1*C +z_h_2*N +
                                 z_h_3*C + z_h_4*C +z_h_5*O +
                                 z_h_6*N + z_h_7*C +z_h_8*N +
                                 z_h_9*N + z_h_10*C ) / ( 5*N + 5*C + 1*O)
                      
                    value =  ( ( ( x_cm_i - x_cm_h )**2 +
                                   (y_cm_i - y_cm_h)**2 + 
                                   (z_cm_i - z_cm_h)**2 ) )**(1/2) 
                       
                    h = h + 11
                    i = i + 11
                    
                    
                coords= pd.DataFrame([residue, time, value])
                coords = coords.transpose()
                                    
                # Multi-chain handling. Newchain is just on/off switch
                # that is used to skip over the first residue of the first chain.
                # Then, when nuewchain mode is True, if previous residue number
                # is larger than current, current becomes previous + 1, and
                # that way residues are updated for every consequent chain.
                # Newchain switch resets on every new frame.
                if int(residue) ==  1 and newchain == False:
                    newchain = True     

                else:
                    if int(coords.iloc[0,0]) < int(coords_last.iloc[0,0]):
                        coords.iloc[0,0] = str(int(coords_last.iloc[0,0]) + 1)
                        newchain = True          
                
                # Coords_last becomes the new updated value of coords.
                coords_last = coords.copy()
                
                # Concat into a temporary smaller file so pandas doesn't
                # have to open the large full file every time. This
                # saves considerable speed.
                # Concat counter just makes tracks so it concats every 5 frames.
                graph_data_temp = pd.concat([graph_data_temp,coords],axis=0,join="outer")
                if concat_counter == 5:
                    graph_data = pd.concat([graph_data,graph_data_temp],axis=0,join="outer")
                    graph_data_temp = pd.DataFrame()
                    concat_counter = 0
            
            elif "END" in str(data.iloc[i,0]) :
                print("---------Finished step ", time, "----------")
                time += 1 
                i += 1
                h = 0
                concat_counter = concat_counter + 1  
                newchain = False # Newchain resets on every "END" (new frame).
        
        graph_data = pd.concat([graph_data,graph_data_temp],axis=0,join="outer")  
        max_resid = int(max(np.array(graph_data[0], dtype = "int")))
        time = graph_data.iloc[len(graph_data)-1,1] # Zero based indexing, zadnji entry je len-1
        mdtraj_time = load_traj.n_frames # Time measurmenet from MDTraj originally uploaded trajectory
        
        # Checkpoint, if our calcualted "time" matched "mdtraj_time", its a good sign.
        print (time, mdtraj_time)
        if time != mdtraj_time:
            raise ValueError("Number of frames mismatch!")
        
        graph_data = graph_data.set_index(np.arange(0, 
                                         len(graph_data), step = 1))
        matrix = pd.DataFrame(data=None, 
                              columns = np.arange(1, int(time)+1, 1), 
                              index = np.arange(1, max_resid+1,1))    
        k = 0                 
        while k < len(graph_data) :
            x = int(graph_data.iloc[k,0])
            y = int(graph_data.iloc[k,1])
            z = float(graph_data.iloc[k,2])
            print(x,y,z,max_resid)
            matrix.loc[x,y] = z
            k += 1
        
        matrix.to_csv(savename, index = False)
        
        print("Saved coordinates from pdb to: ",savename)
        
###############################################################################
#\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\#
###############################################################################

def csv2matrix (file):
    
    # --- Loads the .csv file created with traj2pdb2csv into a pandas dataframe.
    #
    # INPUT: File: Path za csv file koji se generirao sa traj2pdb2csv.
    # OUTPUT: Učita taj file kao numpy array.
    #   npr. matrix = TM_CORE.csv2matrix("moj_file.csv")
    #
    # END
    
    matrix = pd.read_csv(file)
    return(matrix)

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

def matrix2map (matrix, savefig, title, params):
    
    # --- Visualizes the np.array matrix and produces a .png heatmap that is saved to "savefig".
    #
    # INPUTS: 
    #   matrix: Matrica pomaka učitana iz .csv file-a s csv2matrix, np.array
    #   savefig: Path u koji će se spremiti slika koja se generira
    #   title: String koji će biti naslov mape trajektorija i biti prikazan na slici
    #   params: Lista int-ova. Potrebno oblika "[1,2,...67,0]"
    #       params = [x_major, x_minor, y_major, y_minor, vmin, vmax, residues, cmap, aspect]
    #       x_major: lokacija major tick-ova na x osi, npr 50 (svakih pedeset frameova)
    #       x_minor: lokacija minor tick-ova na x osi, npr 10
    #       y_major: lokacija major tick-ova na y osi, npr 20 (svakih 20 residue-a)
    #       y_minor: lokacija minor tick-ova na y osi, npr 1 (svaki residue ima minor tick)
    #       vmin: Minimal value z-osi (colorbar). Za standardne mape 0, za difference map negativan npr. -29
    #       vmax: Maximal value z-osi (colorbar). npr. najveća vrijednost pomaka, npr. 19. 
    #           Za difference map preporučeno da bude simetrično, dakle vmin = -vmax
    #       residues: broj residue-ova
    #       cmap: koji colormap se koristi, vrijednost 0,1,2,3,4
    #           cmap=0 - "Magma", standardni colormap
    #           cmap=1 - "Seismic", standardni colormap za difference map, divergentan oko nule
    #           cmap=2 - "Viridis" s kapicama, clipping najviših i najnižih vrijednost respektivno crven/plav
    #               Najviših ~2% vrijednost prikazano crveno, najnižih 2% vrijednost prikazano plavo
    #               Korisno za standardne mape gdje je bitno prikazati vrijednosti koej izlaze iz raspona
    #           cmap=3 - "Seismic" s kapicama, clipping najviših i najnižih vrijednosti istaknut bojom
    #               Korisno za prikazivati gdje dolazi do clippinga kada vrijednosti izlaze iz raspona z osi
    #           cmap=4 - "Viridis" fragmentiran u osam diskretnih bin-ova,
    #               Za prikazati određene razlike nekih vrijednosti.
    #       aspect: Aspect ratio mape, bude li piksel kvadrat ili ne pa mapa ima automatske dimenzije
    #           aspect=0 - automatski, piksel nije kvadrat nego pravokutnik, mapa je nužno ~2:3 formata
    #           aspect=1 - piksel je nužno kvadrat, aspect ratio mape ovisi o broju frameova i residuea.
    #
    # OUTPUTS: Generira se matplotlib .png slika koja se sprema u "savefig" path. 
    #
    # USAGE:
    #   params = [20, 10, 5, 1, 0, 7, 40, 0, 0]
    #   tm.matrix2map (matrix, "testfig", "title", params)
    #
    # END
    
    print("Making the TrajMap...")
    
    matrix = np.array(matrix)
    matrix = np.pad(matrix, pad_width=((1, 0), (1, 0)), mode="constant", constant_values=np.nan)
    matrix = np.nan_to_num(matrix, nan=0)

    x_major = params[0]
    x_minor = params[1]
    y_major = params[2]
    y_minor = params[3]
    vmin = params[4]
    vmax = params[5]
    residues = params[6]
    cmap = params[7]
    aspect = params[8]

    if cmap == 0 : cmap = "magma"
    elif cmap == 1 :  cmap = "seismic"
    elif cmap == 2 : cmap = viridis_capped
    elif cmap == 3 : cmap = seismic_capped
    elif cmap == 4 : cmap = viridis_segmented
     
    if aspect == 0 : aspect = "auto"
    elif aspect == 1 : aspect = "equal"

    ylabel = "Residue"
    xlabel = "Frame"
    size = 800
    frames = len(matrix[0])
    map_title = str(str("TrajMap") + " " + str(title) )

    ax = plt.subplot(111)
    plt.imshow(matrix, cmap = cmap, vmin = vmin, vmax = vmax, aspect = aspect)
    ax.set_title(map_title)

    ax.invert_yaxis()
    plt.xticks(np.arange(0, frames+1, step= x_major), fontsize = 7)                 
    plt.yticks(np.arange(0, residues+1, step=y_major), fontsize = 7) 
    ax.yaxis.set_minor_locator(MultipleLocator(y_minor)) 
    ax.xaxis.set_minor_locator(MultipleLocator(x_minor))
    plt.ylabel(ylabel)
    plt.xlabel (xlabel)
    plt.colorbar( label = "Shift / Å", fraction=0.029, pad=0.028)
    plt.savefig(savefig, dpi = size, bbox_inches='tight')
    print("TrajMap saved to:", savefig)
    plt.close()

###############################################################################
#\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\#
###############################################################################

def matrix2shift (matrix, params):                                                           
    
    # --- Calculates the np.array of shift averages form the shift matrix in a residue-time range
    #
    # INPUT:
    #   matrix: a np.array of a shift matrix loaded with csv2matrix
    #   params: parameters for the calcualtion of the average shift in a residue-time range
    #       params = [res1, res2, time1, time2] 
    #       res1: int, bottom number of the residue range for the selection, INCLUDED
    #       res2: int, top number of the residue range, EXCLUDED
    #       time1: int, bottom number of the time range for the selection, INCLUDED
    #       time2: int, top of the range for the time selection, EXCLUDED
    #
    #   OUTPUT: a dataframe of reasidue-mean values of shifts in that time range
    #
    #   USAGE: matrix2shift(matrix,[3,6,100,201])
    #       Calcualtes the mean shift value for residues 3,4,5 (6 is excluded)
    #       in a time span from 100-th frame to the 200th frame (frame 201 excluded)
    #
    #       To plot the shifts of a single residue just input the residue number
    #       for both res1 and res2 (res1=res2)
    #
    # END
    
    matrix_array = np.array(matrix)
    matrix = np.pad(matrix, pad_width=((1, 0), (1, 0)), mode="constant", constant_values=np.nan)
    matrix = np.nan_to_num(matrix, nan=0)
    
    res1 = params[0]
    res2 = params[1]
    time1 = params[2]
    time2 = params[3]
    
    output = pd.DataFrame(data = np.arange(time1,time2,1))    
    
    if res1 == res2 :
        output = matrix_array[res1]
    else:
        y = matrix_array[res1:res2,time1:time2]
        
        i = 0
        while i < len(output) : 
            output.iloc[i] = np.average(y[:,i])
            i = i + 1
    return output

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

def shift2graph (shift_data, savefig, title, label, y_params, x_params, roll_avg, color):
    
    # --- Plots the graph from a np.array of shifts calculated with matrix2shift
    #
    # INPUTS:
    #   shift_data: mean-shift dataframe created with matrix2shift
    #   savefig: path to where the graph will be saved as a .png, a string
    #   title: the title that will be displayed on the graph, a string
    #   lable: the label for the curve that will be displayed in the graph legend, a string
    #   y_params: a list of parameters for the y axis containing shift vlues
    #       y_params = [y_min, y_max, y_step, y_tick]
    #           y_min: minimum value of the y axis
    #           y_max: max value of the y axis
    #           y_step: steps of numbers displayed on the y axis
    #           y_tick: steps of minor tickmarks
    #   x_params: a list of parameters for the x axis containing timeframe
    #       x_params = [x_min, x_max, x_step, x_tick]
    #           x_min: minimum value of the x axis
    #           x_max: max value of the x axis
    #           x_step: steps of numbers displayed on the x axis
    #           x_tick: steps of minor tickmarks
    #   roll_avg: integer, window size with which the rolling average is calcualted
    #       The rolling average is calcualted as the mean value of the window of the selected size
    #       For details see np.rolling documentation
    #   color: color of the graph, string, supports standard numpy colors (red, black,blue, salmon, skyblue, darkorchid...)
    #       For the full list of colors available consult matplotlib colors documentation
    #
    # OUTPUTS: Saves the graph in "savefig" path as a .png
    #
    # USAGE:
    #   shift2graph(shift_data, "figure.png", "Mean shift of residues 1 to 4 in times 0 to frame 200",
    #               "residues 1-4", [0,10,2,1], [0,200,20,5], 15, "thistle")
    #
    # END
    
    y_min = y_params[0]
    y_max = y_params[1]
    y_step = y_params[2]
    y_tick = y_params[3]
    
    x_min = x_params[0]
    x_max = x_params[1]
    x_step = x_params[2]
    x_tick = x_params[3]
                    
    size = 800
    shift_data = pd.DataFrame(shift_data, dtype = "float64")
    roll_avg = shift_data.rolling(roll_avg).mean()
    ax = plt.subplot(111)
    plt.plot(shift_data, linewidth=0.3, color=color, label = label)
    ax.legend(loc='upper left',
              fancybox=True, shadow=True, prop={'size': 7.5})
    plt.plot(roll_avg, linewidth=1, color=color) 

    ax.set_xlim(x_min, x_max) 
    ax.set_ylim(y_min) 
    plt.yticks(np.arange(y_min, y_max, step=y_step)) 
    plt.xticks(np.arange(x_min, x_max + x_step, step=x_step)) 
    plt.title(title)
    plt.xlabel("Frame")
    plt.ylabel ("Shift / Å")
    ax.yaxis.set_minor_locator(MultipleLocator(y_tick)) 
    ax.xaxis.set_minor_locator(MultipleLocator(x_tick))

    plt.savefig(savefig, dpi= size)
    plt.close()

###############################################################################
#\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\#
###############################################################################

def matrix_average(*matrices):
    
    # --- Calcualtes the element-wise average of any number of matrices ---
    #
    # INPUT: Any number of matrices loaded with csv2matrix
    #
    # OUTPUT: Element-wise average of provided matrices as a numpy array
    #
    #   USAGE: 
    #      avg_matrix = matrix_average(matrix1,matrix2,matrix3)
    #      All matrices have to have the same dimensions.
    #
    # END
    
    if len(matrices) < 2:
        raise ValueError("At least two matrices are required.")

    matrices = [np.asarray(m) for m in matrices]
    shape = matrices[0].shape

    for i, matrix in enumerate(matrices[1:], start=2):
        if matrix.shape != shape:
            raise ValueError(
                f"Matrix 1 has shape {shape}, but matrix {i} "
                f"has shape {matrix.shape}.")

    output_matrix = np.mean(matrices, axis=0)
    
    return output_matrix

###############################################################################
#/////////////////////////////////////////////////////////////////////////////#
###############################################################################

def matrix_diff(matrix_A, matrix_B):
    
    # --- Calculates the difference map and loads it in as a numpy array ---
    #
    # INPUT: Varijable u koje su asignirane matrice pomaka učitane s csv2matrix
    #
    # OUTPUT: Razlika elemenata matrice A - matrice B, oblika A-B.
    #
    # USAGE:
    #   diff_matrix = matrix_difference(csv2matrix("matrica1.csv"), csv2matrix("matrica2.csv"))
    #   Potrebno da dvije matrice budu istih dimenzija.
    #
    # END
    
    if matrix_A.shape != matrix_B.shape:
            raise ValueError("Matrix shape mismatch! Matrices have to have the same shape.")
            
    output_matrix = matrix_A - matrix_B
    return output_matrix

###############################################################################
#|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||#
###############################################################################

#---------------------------------------------------------------------#
#                                                                     #
#---  A  D  D  I  T  I  O  N  A  L      C  O  L  O  R  M  A  P  S  ---#
#                                                                     #
#---------------------------------------------------------------------#

if True:
    
    # --- Viridis capped ---
    colors = mpl.colormaps['viridis'](np.linspace(0, 1, 256))
    colors[:5] = mcolors.to_rgba('blue')
    colors[250:] = mcolors.to_rgba('red')
    viridis_capped = mcolors.ListedColormap(
        colors, name='viridis_capped')
    
    # --- Seismic capped ---
    colors = mpl.colormaps['seismic'](np.linspace(0, 1, 256))
    colors[:5] = mcolors.to_rgba('cyan')
    colors[250:] = mcolors.to_rgba('fuchsia')
    seismic_capped = mcolors.ListedColormap(
        colors, name='seismic_capped')
    
    # --- Viridis segmented (8 discrete colors) ---
    viridis_segmented = mpl.colormaps['viridis'].resampled(8)

###############################################################################
#-----------------------------------------------------------------------------#
#END END END END END END END END END END END END END END END END END END END E#
#-----------------------------------------------------------------------------#
############################################################################END



