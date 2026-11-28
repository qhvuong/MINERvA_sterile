import os,sys,time

#Return True if found
def AuditCheck(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,j,k,tkidict,allfiles,sample=""):
    if not transverseMode:

        if(stage=="MuonSelectionHists"):
            prefixfn = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root"%(multiplicity,sample,playlist)
            prefixfn2 = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.log"%(multiplicity,sample,playlist)
        elif(stage=="EffPurityHists"):
            prefixfn = "EffPurity_MakeFlux-1_%s.root"%(playlist)
            prefixfn2 = "EffPurity_MakeFlux-1_%s.log"%(playlist)
        elif(stage=="MigrationMatrixHists_Spec"):
            #prefixfn = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_pzptreco_%s.root"%(playlist)
            #prefixfn2 = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_pzptreco_%s.log"%(playlist)
            prefixfn = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_enuproxyE_%s.root"%(playlist)
            prefixfn2 = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_enuproxyE_%s.log"%(playlist)
        else:#Just rerun the file
            prefixfn = "gooblegobble"
            prefixfn2 = "gooblegobble"
        found_root = False
        found_log = False
        rootfile = ""
        logfile  = ""
        for f in allfiles:
            if f.find(prefixfn)!=-1:
                found_root = True
                rootfile = f.rstrip("\n")
            if f.find(prefixfn2)!=-1: 
                found_log = True
                logfile = f.rstrip("\n")
        pass_TNet = True
        if found_log:
            grep = os.popen("grep TNet %s"%(logfile)).readlines()
            if(len(grep)>0):
                pass_TNet = False
        if not pass_TNet:
            print "Removing bad file and resubmitting"
            print rootfile
            print logfile
            os.system("rm -fv %s"%(rootfile))
            os.system("rm -fv %s"%(logfile))
            return False
        if found_root and found_log:
            return True #All is well don't submit        

    else:
        if not TKITKI:
            print outdir,sample,playlist
            if(stage=="MuonSelectionHists"):
                prefixfn = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root"%(multiplicity,sample,playlist)
                prefixfn2 = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s_-1_-1.log"%(multiplicity,sample,playlist)
            elif(stage=="EffPurityHists"):
                prefixfn = "EffPurity_MakeFlux-1_%s.root"%(playlist)
                prefixfn2 = "EffPurity_MakeFlux-1_%s_-1_-1.log"%(playlist)
            elif(stage=="MigrationMatrixHists"):
                prefixfn = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-2_%s_%s.root"%(tkidict[j],playlist)
                prefixfn2 = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-2_%s_%s.log"%(tkidict[j],playlist)
            else:#Just rerun the file
                prefixfn = "gooblegobble"
                prefixfn2 = "gooblegobble"
            found_root = False
            found_log = False
            rootfile = ""
            logfile  = ""
            for f in allfiles:
                if f.find(prefixfn)!=-1:
                    found_root = True
                    rootfile = f.rstrip("\n")
                if f.find(prefixfn2)!=-1: 
                    found_log = True
                    logfile = f.rstrip("\n")
            pass_TNet = True
            if found_log:
                grep = os.popen("grep TNet %s"%(logfile)).readlines()
                if(len(grep)>0):
                    pass_TNet = False
            if not pass_TNet:
                print "Removing bad file and resubmitting"
                print rootfile
                print logfile
                os.system("rm -fv %s"%(rootfile))
                os.system("rm -fv %s"%(logfile))

                return False
            if found_root and found_log:
                return True #All is well don't submit        

        else:
#            print "Checking TKITKIT"
            prefixfn = ""
            prefixfn2 = ""
            if(stage=="MuonSelectionHists"):
                prefixfn = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root_%s_%s.root"%(multiplicity,sample,playlist,tkidict[j],tkidict[k])
                prefixfn2 = "MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s_%s_%s.log"%(multiplicity,sample,playlist,j,k)
            elif(stage=="EffPurityHists"):
                prefixfn = "EffPurity_MakeFlux-1_%s.root_%s_%s.root"%(playlist,tkidict[j],tkidict[k])
                prefixfn2 = "EffPurity_MakeFlux-1_%s_%s_%s.log"%(playlist,j,k)
            elif(stage=="MigrationMatrixHists"):
                prefixfn = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-2_%s.root_%s_%s.root"%(playlist,tkidict[j],tkidict[k])
                prefixfn2 = "Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-2_%s_tkitki_%s_%s.log"%(playlist,j,k)
            found_root = False
            found_log = False
            rootfile = ""
            logfile  = ""
            for f in allfiles:
                if f.find(prefixfn)!=-1:
                    found_root = True
                    rootfile = f.rstrip("\n")
                if f.find(prefixfn2)!=-1: 
                    found_log = True
                    logfile = f.rstrip("\n")
            pass_TNet = True
            if found_log:
                grep = os.popen("grep TNet %s"%(logfile)).readlines()
                if(len(grep)>0):
                    pass_TNet = False
            if not pass_TNet:
                print "Removing bad file and resubmitting"
                print rootfile
                print logfile
                os.system("rm -fv %s"%(rootfile))
                os.system("rm -fv %s"%(logfile))
                return False
            if found_root and found_log:
                return True #All is well don't submit        


def SubmitJob(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,min_config,max_config,config_skip,tkidict,allfiles,sample=""):

    if not transverseMode:
        cmd = "python SubmitPlaylistToGrid.py --outdir %s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s"%(outdir,stage,playlist,multiplicity,configuration)
        if(sample!=""):#Used for Signal/MichelSideBand/BlobSideBand/MicBlobSideBand
            cmd = cmd + " --sample %s "%(sample)

        alreadyHave = AuditCheck(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,0,0,tkidict,allfiles,sample)
        if not alreadyHave:
            print cmd
            os.system(cmd)

    if transverseMode:
        outdir_subdir = ""
        if(stage=="MuonSelectionHists"): 
            outdir_subdir = "selection_"+sample
        elif(stage=="EffPurityHists"): 
            outdir_subdir = "efficiency"
        elif(stage.find("MigrationMatrixHists")!=-1):
            outdir_subdir = "migration"
            
        if not TKITKI:
            cmd = "python SubmitPlaylistToGrid.py --outdir %s/%s --stage %s  --playlist %s --multiplicity %s --limitmc -1 %s --tag transverse"%(outdir,outdir_subdir,stage,playlist,multiplicity,configuration)
            if(sample!=""):#Used for Signal/MichelSideBand/BlobSideBand/MicBlobSideBand
                cmd = cmd + " --sample %s "%(sample)
            if(stage.find("MigrationMatrixHists")!=-1):#loop over variables
                for i in range(min_config,max_config):
                    if i in config_skip: continue
#                    if(i!=6): continue
                    cmd = cmd + " --migration_var %s"%tkidict[i]
                    alreadyHave = AuditCheck(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,i,0,tkidict,allfiles,sample)
                    if not alreadyHave:
                        print cmd
                        os.system(cmd)
                    else:
                        print "I already have ",stage,multiplicity,playlist,configuration

            else:
                alreadyHave = AuditCheck(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,0,0,tkidict,allfiles,sample)
                if not alreadyHave:
                    print cmd
                    os.system(cmd)
                else:
                    print "I already have ",stage,multiplicity,playlist,configuration

        else:
            for i in range(min_config,max_config):
                for j in range(min_config,max_config):
                    if j>=i or i in config_skip or j in config_skip or i in config_skip: continue 
                    alreadyHave = AuditCheck(transverseMode,TKITKI,stage,multiplicity,playlist,configuration,outdir,i,j,tkidict,allfiles,sample)
                    alreadyHave=False
                    if not alreadyHave:
                        cmd = "python SubmitPlaylistToGrid.py --outdir %s/%s --stage %s --playlist %s --multiplicity %s --limitmc -1 %s --tag transverse --xtype %d --ytype %d"%(outdir_key,outdir_subdir,stage,playlist,multiplicity,configuration,i,j)
                        if(sample!=""):#Used for Signal/MichelSideBand/BlobSideBand/MicBlobSideBand
                            cmd = cmd + " --sample %s "%(sample)
                        print cmd
                        os.system(cmd)
                    else:
                        print "I already have ",stage,multiplicity,playlist,configuration,i,j


####################
##USEROPTIONS HERE##
####################

#Stage Boolean
Eff = True
Sel = True
Mig2D= True
Mig3D = True
TKITKI = True
#CV processing only
doCVOnly = False

#DoAll
doAll = True


#MuonSelection Configs
selection_samples = ["Signal","MichelSideBand","BlobSideBand","MicBlobSideBand"]
#selection_samples = ["MicBlobSideBand"]
selection_multiplicity = ["0","1","2"]
#selection_multiplicity = ["2"]

#MigrationMatrix Configs
mig_multiplicity = ["0"]

#EffPurity Configs
eff_multiplicity = ["0"]



variable_dict =[]
variable_dict.append("muonPz")#0
variable_dict.append("dalphat")#1
variable_dict.append("dphit")#2
variable_dict.append("pn")#3
variable_dict.append("dpt")#4
variable_dict.append("dptx")#5
variable_dict.append("dpty")#6
variable_dict.append("tp")
variable_dict.append("ptheta")#8
variable_dict.append("signed")#9
variable_dict.append("signeddalphat")#10
variable_dict.append("signeddphit")
variable_dict.append("dthetaR")
variable_dict.append("dthetaP")
variable_dict.append("dPR")
variable_dict.append("dPP")#15
variable_dict.append("dPRi")
variable_dict.append("dPPi")
variable_dict.append("recoil")#18
variable_dict.append("dpl")
variable_dict.append("thetapn")#20

#variable_dict.append("q3")

min_config = 0
max_config = len(variable_dict)
#config_skip = range(10,18)
config_skip = []
for i in range(0,21):
    if(i!=5 and i!=6 and i!=4 and i!=1 and i!=18 and i!=20 and i!=7): config_skip.append(i)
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
triplediffmode = False

if os.environ["MY_CCQENU"].find("CCQENuInclusive")!=-1: inclusiveMode = True
if os.environ["MY_CCQENU"].find("CCQENuTransverse")!=-1: transverseMode = True
if os.environ["MY_CCQENU"].find("CCQENuPion2D")!=-1: pionMode = True
if os.environ["MY_CCQENU"].find("CCQENuIMD")!=-1: IMDMode = True
if os.environ["MY_CCQENU"].find("CCQENu3D")!=-1: triplediffmode = True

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
#playlists = ["minervame1A","minervame1B","minervame1C","minervame1D","minervame1E","minervame1F"]
#playlists = ["minervame1L"]
#playlists = ["minerva1","minerva7","minerva9","minerva13C","minerva13C_2p2h"]
#playlists = ["minerva1","minerva7","minerva9","minerva13C"]

#playlists = ["minerva13C_2p2h"]
#playlists_anti = ["minervame5A","minervame6A","minervame6B","minervame6C","minervame6D","minervame6E","minervame6F","minervame6G","minervame6H","minervame6I","minervame6J"]
if(IMDMode):
    for p in playlists_anti:
        playlists.append(p)


#configurations
config ={}
#config["CV"]=" --piontune --2p2h --rpa "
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
#config["Nuclear_Screen"] = " --piontune --2p2h --rpa --nuclearscreen "
config["MnvTunev1_Zexp_BubbleChamber"] = " --piontune --2p2h --rpa --zexpansion --bubblechamber "
#config["MnvTunev1_Zexp_BubbleChamber_PtRecoil"] = " --piontune --2p2h --rpa --zexpansion --bubblechamber --ptrecoil "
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
    elif(key=="Nuclear_Screen"):
        outdir_key = outdir_key+"_CV_Nuclear_Screen"
    elif(key=="MnvTunev1_Zexp_BubbleChamber"):
        outdir_key = outdir_key+"_CV_Zexp_Bubble"
    elif(key=="MnvTunev1_Zexp_BubbleChamber_PtRecoil"):
        outdir_key = outdir_key+"_CV_Zexp_Bubble_PtRecoil"
  
    else:
        print "Unknown configuration-%s. Quiting."%(key)
        sys.exit(1)

    print "ORIGINAL",config[key]
#    if(transverseMode and key!="CVElastic" ): 
#        config[key]+= " --elasticfsi "
    #if(triplediffmode):
        #config[key]+= " --neutronCVRW "
    print "MODIFIED",config[key]

    allfiles = []
    if(os.path.isdir(outdir_key)):
        allfiles = os.popen("find %s -type f"%(outdir_key)).readlines()
    
    #Selection Histograms
    
    for sample in selection_samples:
        for multiplicity in selection_multiplicity:
            for playlist in playlists:
                if(Sel): 
                    SubmitJob(transverseMode,TKITKI,"MuonSelectionHists",multiplicity,playlist,config[key],outdir_key,min_config,max_config,config_skip,variable_dict,allfiles,sample)
    #Efficiency
    for multiplicity in eff_multiplicity:
        for playlist in playlists:
            if(Eff):
                SubmitJob(transverseMode,TKITKI,"EffPurityHists",multiplicity,playlist,config[key],outdir_key,min_config,max_config,config_skip,variable_dict,allfiles,"")
    #Migration
    for multiplicity in mig_multiplicity:
        for playlist in playlists:
            if(Mig2D):
                SubmitJob(transverseMode,TKITKI,"MigrationMatrixHists",multiplicity,playlist,config[key],outdir_key,min_config,max_config,config_skip,variable_dict,allfiles,"")
            if(Mig3D):
                SubmitJob(transverseMode,TKITKI,"MigrationMatrixHists_Spec",multiplicity,playlist,config[key],outdir_key,min_config,max_config,config_skip,variable_dict,allfiles,"")



