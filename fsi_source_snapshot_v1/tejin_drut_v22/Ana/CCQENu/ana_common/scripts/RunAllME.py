import os,sys,time

#Stage Boolean
Eff = True
Sel = True
Mig2D= True
Mig3D = False
TKITKI = True
#CV processing only
doCVOnly = False

#DoAll
doAll = True


#MuonSelection Configs
selection_samples = ["Signal","MichelSideBand","BlobSideBand","MicBlobSideBand"]
#selection_samples = ["Signal"]
selection_multiplicity = ["0","1","2"]
#selection_multiplicity = ["2"]

#MigrationMatrix Configs
mig_multiplicity = ["0"]

#EffPurity Configs
eff_multiplicity = ["0"]



variable_dict =[]
variable_dict.append("muonPz")#0
variable_dict.append("dalphat")
variable_dict.append("dphit")
variable_dict.append("pn")
variable_dict.append("dpt")
variable_dict.append("dptx")#5
variable_dict.append("dpty")
variable_dict.append("tp")
variable_dict.append("ptheta")#8
variable_dict.append("signed")#9
variable_dict.append("signeddalphat")#10
variable_dict.append("signeddphit")#11
variable_dict.append("dthetaR")
variable_dict.append("dthetaP")
variable_dict.append("dPR")
variable_dict.append("dPP")
variable_dict.append("dPRi")
variable_dict.append("dPPi")#17
variable_dict.append("recoil")#18
variable_dict.append("dpl")#19

min_config = 0
max_config = len(variable_dict)
config_skip = range(10,17)
#max_config = 10

#Check if the grid will be overloaded
def CheckGrid(mycut):
    cutoff = mycut
    while(True):
        numjobs = os.popen("jobsub_q --user drut1186|wc -l").readlines()
        if(len(numjobs)!=1): time.sleep(300)
        if(int(numjobs[0].rstrip("\n")) < cutoff): break
        else: time.sleep(300)



transverseMode = False
inclusiveMode = False
pionMode = False
IMDMode = False

if os.environ["MY_CCQENU"].find("CCQENuInclusive")!=-1: inclusiveMode = True
if os.environ["MY_CCQENU"].find("CCQENuTransverse")!=-1: transverseMode = True
if os.environ["MY_CCQENU"].find("CCQENuPion2D")!=-1: pionMode = True
if os.environ["MY_CCQENU"].find("CCQENuIMD")!=-1: IMDMode = True

if inclusiveMode or IMDMode:
    selection_samples = ["Signal"]
    selection_multiplicity = ["0"]
if transverseMode:
#    selection_samples = ["Signal"]
    selection_samples = ["Signal","MichelSideBand","BlobSideBand","MicBlobSideBand"]
#    selection_samples = ["MichelSideBand","BlobSideBand","MicBlobSideBand"]
    selection_multiplicity = ["2"]
    mig_multiplicity = ["2"]
    eff_multiplicity = ["2"]
if pionMode:
    selection_multiplicity = ["1","2"]
    mig_multiplicity = ["0"]
    eff_multiplicity = ["0"]
    selection_samples = ["Signal"]

print "I am running in the following mode: Eff",Eff,"Sel",Sel,"Mig2D",Mig2D,"Mig3D",Mig3D,"doCVOnly",doCVOnly,"doAll",doAll,"transverseMode",transverseMode,"inclusiveMode",inclusiveMode,"pionMode",pionMode,"IMDMode",IMDMode
raw_input("Ok?")

if transverseMode: tag = "transverse"
if inclusiveMode: tag = "inclusive"
if pionMode: tag = "pion"
if IMDMode: tag = "IMD"
#playlists
playlists = ["minervame1A","minervame1B","minervame1C","minervame1D","minervame1E","minervame1F","minervame1G","minervame1L","minervame1M","minervame1N","minervame1O","minervame1P"]
playlists_anti = ["minervame5A","minervame6A","minervame6B","minervame6C","minervame6D","minervame6E","minervame6F","minervame6G","minervame6H","minervame6I","minervame6J"]
if(IMDMode):
    for p in playlists_anti:
        playlists.append(p)


#configurations
config ={}
config["CV"]=" --piontune --2p2h --rpa "
#config["CV_PtRecoil"]=" --piontune --2p2h --rpa --ptrecoil "
#config["default"]= ""
#config["pion"]=" --piontune "
#config["pionrpa"]= " --piontune --rpa "
#config["pion2p2h"]= " --piontune --2p2h "
#config["CVResPionNieves"]=" --piontune --2p2h --rpa --resrpanieves "
#config["CVResPionMINOS"]=" --piontune --2p2h --rpa --resrpaminos "
#config["CVLowq2MINERvA"]=" --piontune --2p2h --rpa --minervalowq2"
#config["CVElastic"]=" --piontune --2p2h --rpa --elasticfsi"
#config["ZExpansion"]= " --piontune --2p2h --rpa --zexpansion "
#config["MK"]=" --piontune --2p2h --rpa --minoopion"
#config["MK"]=" --2p2h --rpa --minoopion"#Run for v102 inclusive.
#config["DIS_NCTEQ"]= " --piontune --2p2h --rpa --dis_ncteq "
#config["DIS_NCTEQNU"]= " --piontune --2p2h --rpa --dis_ncteqnu "
#config["DIS_AMU"]=" --piontune --2p2h --rpa --dis_amu "
#config["minervaq2qe"] = " --piontune --2p2h --rpa --minervaq2qe "
#config["ISI_nuwro_lfg"] = " --piontune --2p2h --rpa --isinuwrolfg "
#config["ISI_nuwro_sf"] = " --piontune --2p2h --rpa --isinuwrosf "

###############################
###############################
outdir = sys.argv[1]
if(outdir[-1:]=="/"):
    print "Removing trailing /"
    outdir = outdir.rstrip("/")


#submit MichelQualityHistsImproved
for key in config.keys():
    if(key!="CV" and doCVOnly and not doAll):
        continue
    if(key=="CV" and not doCVOnly and not doAll):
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
    elif(key=="CV_PtRecoil"):
        outdir_key = outdir_key+"_CV_PtRecoil"
    elif(key=="CVResPionNieves"):
        outdir_key = outdir_key+"_CV_RPA_Res_Nieves"
    elif(key=="CVResPionMINOS"):
        outdir_key = outdir_key+"_CV_RPA_Res_MINOS"
    elif(key=="ZExpansion"):
        outdir_key = outdir_key+"_CV_ZExpansion"
    elif(key=="DIS_NCTEQ"):
        outdir_key = outdir_key+"_CV_DIS_NCTEQ"
    elif(key=="DIS_NCTEQNU"):
        outdir_key = outdir_key+"_CV_DIS_NCTEQNU"
    elif(key=="DIS_AMU"):
        outdir_key = outdir_key+"_CV_DIS_AMU"
    elif(key=="CVLowq2MINERvA"):
        outdir_key = outdir_key+"_CV_minerva_joint_lowq2"
    elif(key=="CVElastic"):
        outdir_key = outdir_key+"_CV_Elastic_FSI"
    elif(key=="MK"):
        outdir_key = outdir_key+"_CV_MK"
    elif(key=="minervaq2qe"):
        outdir_key = outdir_key+"_CV_q2qe"
    elif(key=="ISI_nuwro_lfg"):
        outdir_key = outdir_key+"_CV_ISI_NuWro_LFG"
    elif(key=="ISI_nuwro_sf"):
        outdir_key = outdir_key+"_CV_ISI_NuWro_SF"
  
    else:
        print "Unknown configuration-%s. Quiting."%(key)
        sys.exit(1)

    print "ORIGINAL",config[key]
    if(transverseMode and key!="CVElastic" ): 
        config[key]+= " --elasticfsi "
    print "MODIFIED",config[key]


#Submit MuonSelection
    for sam in selection_samples:
        if not Sel: break
        for mul in selection_multiplicity:
            for pl in playlists:
                if not transverseMode:
                    cmd = "python SubmitPlaylistToGrid.py --outdir %s --stage %s --sample %s --playlist %s --multiplicity %s --limitmc -1 %s"%(outdir_key,"MuonSelectionHists",sam,pl,mul,config[key])
                    print cmd
#                    CheckGrid(300)
                    os.system(cmd)
                if transverseMode:
                    outdir_subdir = "selection_"+sam
                    
                    cmd = "python SubmitPlaylistToGrid.py --outdir %s/%s --stage %s --sample %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s"%(outdir_key,outdir_subdir,"MuonSelectionHists",sam,pl,mul,config[key],tag)
                    print cmd
                    #CheckGrid(300)
                    if(not TKITKI): os.system(cmd)
                    if(TKITKI):
                        for i in range(min_config,max_config):
                            for j in range(min_config,max_config):
                                if j>=i or i in config_skip or j in config_skip: continue 
                                cmd = "python SubmitPlaylistToGrid.py --outdir %s/%s --stage %s --sample %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,outdir_subdir,"MuonSelectionHists",sam,pl,mul,config[key],tag,i,j)
                                #dphi vs dalpha 2,1
                                #tp vs dpt 7,4
                                #if(i==2 and j==1):
                                print cmd
                                os.system(cmd)

#Submit Efficiency
    for mul in eff_multiplicity:
        if not Eff: break
        for pl in playlists:
            if not transverseMode:
                cmd = "python SubmitPlaylistToGrid.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s"%(outdir_key,"EffPurityHists",pl,mul,config[key])
                print cmd
                os.system(cmd)
            if transverseMode:
                cmd = "python SubmitPlaylistToGrid.py --outdir %s/efficiency --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s"%(outdir_key,"EffPurityHists",pl,mul,config[key],tag)
                print cmd
                if(not TKITKI): os.system(cmd)
                if(TKITKI):
                    for i in range(min_config,max_config):
                        for j in range(min_config,max_config):
                            if j>=i or i in config_skip or j in config_skip: continue 

                            cmd = "python SubmitPlaylistToGrid.py --outdir %s/efficiency --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,"EffPurityHists",pl,mul,config[key],tag,i,j)
                            #if(i==2 and j==1):
                            print cmd
                            os.system(cmd)


#Submit Migration
    for mul in mig_multiplicity:
        for pl in playlists:
            if not transverseMode:
                cmd = "python SubmitPlaylistToGrid.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s"%(outdir_key,"MigrationMatrixHists",pl,mul,config[key])
                print cmd
                if(Mig2D):
                    os.system(cmd)
            ####3D code
                cmd = "python SubmitPlaylistToGrid.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s"%(outdir_key,"MigrationMatrixHists_Spec",pl,mul,config[key])
                print cmd
                if(Mig3D): os.system(cmd)
            if transverseMode:
                for i in range(min_config,max_config):
                    if i in config_skip: continue
                    cmd = "python SubmitPlaylistToGrid.py --outdir %s/migration --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --migration_var %s"%(outdir_key,"MigrationMatrixHists",pl,mul,config[key],tag,variable_dict[i])
                    print cmd            
                    if(Mig2D): 
                        if(not TKITKI): os.system(cmd)
                if(TKITKI):
                    for i in range(min_config,max_config):
                        for j in range(min_config,max_config):
                            if j>=i or i in config_skip or j in config_skip: continue 
                            cmd = "python SubmitPlaylistToGrid.py --outdir %s/migration --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag %s --xtype %d --ytype %d"%(outdir_key,"MigrationMatrixHists",pl,mul,config[key],tag,i,j)
                            print cmd
                            if(Mig2D): 
                                #if(i==2 and j==1):
                                print cmd
                                os.system(cmd)





