import os,sys

#MuonSelection Configs
selection_samples = ["Signal","MichelSideBand","BlobSideBand","MicBlobSideBand"]
#selection_samples = ["MicBlobSideBand"]
selection_multiplicity = ["2"]

#MigrationMatrix Configs
mig_multiplicity = ["2"]

#EffPurity Configs
eff_multiplicity = ["2"]


#playlists
playlists = ["minervame1A","minervame1B","minervame1C","minervame1D","minervame1E","minervame1F","minervame1G","minervame1L","minervame1M","minervame1N","minervame1O","minervame1P"]
#playlists = ["minervame1L"]

#configurations
config ={}
config["CV"]=" --piontune --2p2h --rpa "
config["default"]= ""
config["pion"]=" --piontune "
config["pionrpa"]= " --piontune --rpa "
config["pion2p2h"]= " --piontune --2p2h "
config["CVResPionNieves"]=" --piontune --2p2h --rpa --resrpanieves "
config["CVResPionMINOS"]=" --piontune --2p2h --rpa --resrpaminos "

tag = "transverse"

min_config = 0
max_config = 11

###############################
###############################
outdir = sys.argv[1]
if(outdir[-1:]=="/"):
    print "Removing trailing /"
    outdir = outdir.rstrip("/")


#if(os.path.isdir(outdir)):
#    sys.exit("This output directory exists. Use a new one.")
#submit MichelQualityHistsImproved
for key in config.keys():
    if(key!="CV"):
        continue
    print "I'm working on",key
    outdir_key = outdir
    if(key=="default"):
        outdir_key = outdir_key+"_default"
    elif(key=="pion"):
        outdir_key = outdir_key+"_piontune"
    elif(key=="pionrpa"):
        outdir_key = outdir_key+"_pion_rpa"
    elif(key=="pion2p2h"):
        outdir_key = outdir_key+"_pion_2p2h"
    elif(key=="CV"):
        outdir_key = outdir_key+"_CV"
    elif(key=="CVResPionNieves"):
        outdir_key = outdir_key+"_CV_RPA_Res_Nieves"
    elif(key=="CVResPionMINOS"):
        outdir_key = outdir_key+"_CV_RPA_Res_MINOS"
    else:
        print "Unknown configuration-%s. Quiting."%(key)
        sys.exit(1)

#Submit Efficiency
    for mul in eff_multiplicity:
        for pl in playlists:

            for i in range(min_config,max_config+1):
                for j in range(min_config,max_config+1):
                    if j>=i: continue 
                    cmd = "python SubmitPlaylistToGrid_Transverse.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,"EffPurityHists",pl,mul,config[key],tag,i,j)
                    print cmd
                    os.system(cmd)

#Submit Migration
    for mul in mig_multiplicity:
        for pl in playlists:
            cmd = "python SubmitPlaylistToGrid_Transverse.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s"%(outdir_key,"MigrationMatrixHists",pl,mul,config[key],tag)
            print cmd
            os.system(cmd)
            for i in range(min_config,max_config+1):
                for j in range(min_config,max_config+1):
                    if j>=i: continue 
                    cmd = "python SubmitPlaylistToGrid_Transverse.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,"MigrationMatrixHists",pl,mul,config[key],tag,i,j)
                    print cmd
                    os.system(cmd)
                    
#Submit MuonSelection
    for sam in selection_samples:
        for mul in selection_multiplicity:
            for pl in playlists:
                for i in range(min_config,max_config+1):
                    for j in range(min_config,max_config+1):
                        if j>=i: continue 
                        cmd = "python SubmitPlaylistToGrid_Transverse.py --outdir %s --stage %s --sample %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,"MuonSelectionHists",sam,pl,mul,config[key],tag,i,j)
                        print cmd
                        os.system(cmd)
