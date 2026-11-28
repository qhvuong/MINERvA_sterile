import os,sys,time
from optparse import OptionParser

transverseMode = False
inclusiveMode = False
IMDMode = False
tripleMode = False
if os.environ["MY_CCQENU"].find("CCQENuTransverse")!=-1: transverseMode = True
if os.environ["MY_CCQENU"].find("CCQENuInclusiveME")!=-1: inclusiveMode = True
if os.environ["MY_CCQENU"].find("CCQENuIMD")!=-1: IMDMode = True
if os.environ["MY_CCQENU"].find("CCQENu3DME")!=-1: tripleMode = True

exclude_list = ["Ana/CCQENuInclusiveME","Ana/CCQENuIMD","Ana/CCQENuTransverse","Ana/CCQENu3DME"]

if(transverseMode): 
    exclude_list.pop(2)
elif(inclusiveMode):
    exclude_list.pop(0)
elif(IMDMode):
    exclude_list.pop(1)
elif(tripleMode):
    exclude_list.pop(3)

exclude_string = ""
for el in exclude_list:
    exclude_string=exclude_string+" --exclude '%s' "%el

def submitJob(opts,wrapper_name,memory):
    os.system("chmod 777 %s"%(wrapper_name))
    configstring = ""
    if(opts.piontune):
        configstring+=" -e DOPIONTUNE "
        os.environ["DOPIONTUNE"]="1"
        
    if(opts.rpa):
        configstring+=" -e DOCCQERPA "
        os.environ["DOCCQERPA"]="1"

    if(opts.do2p2h):
        configstring+=" -e DO2P2HTUNE "
        os.environ["DO2P2HTUNE"] = "1"

    if(opts.resrpanieves):
        configstring+=" -e DORPARESNIEVES "
        os.environ["DORPARESNIEVES"] = "1"

    if(opts.resrpaminos):
        configstring+=" -e DORPARESMINOS "
        os.environ["DORPARESMINOS"] ="1"

    if(opts.zexpansion):
        configstring+=" -e DOZEXP "
        os.environ["DOZEXP"]="1"

    if(opts.dis_ncteq):
        configstring+=" -e DONCTEQ "
        os.environ["DONCTEQ"]="1"

    if(opts.dis_ncteqnu):
        configstring+=" -e DONCTEQNU "
        os.environ["DONCTEQNU"]="1"

    if(opts.dis_amu):
        configstring+=" -e AMU "
        os.environ["AMU"] = "1"

    if(opts.elasticfsi):
        configstring+=" -e DOELASTICFSIQE "
        os.environ["DOELASTICFSIQE"] = "1"

    if(opts.absorptionfsi):
        configstring+=" -e DOABSFSIRES "
        os.environ["DOABSFSIRES"] = "1"

    if(opts.minervalowq2):
        configstring+=" -e DOMINERVALOWQ2 "
        os.environ["DOMINERVALOWQ2"] = "1"

    if(opts.minoopion):
        configstring+=" -e DOMINOOPION "
        os.environ["DOMINOOPION"]="1"

    if(opts.minerva_q2qe):
        configstring+=" -e DOMINERVAQ2QE "
        os.environ["DOMINERVAQ2QE"]="1"

    if(opts.ptrecoil):
        configstring+=" -e DOPTRECOILREWEIGHT "
        os.environ["DOPTRECOILREWEIGHT"]="1"

    if(opts.isi_nuwro_lfg):
        configstring+=" -e DOQ2KFREWEIGHTLFG "
        os.environ["DOQ2KFREWEIGHTLFG"]="1"

    if(opts.isi_nuwro_sf):
        configstring+=" -e DOQ2KFREWEIGHTSF "
        os.environ["DOQ2KFREWEIGHTSF"]="1"

    if(opts.nuclear_screen):
        configstring+=" -e DONUCLEARSCREEN "
        os.environ["DONUCLEARSCREEN"]="1"

    if(opts.neutronCVRW):
        configstring+=" -e DONEUTRONCVRW "
        os.environ["DONEUTRONCVRW"] = "1"
        configstring+=" -e DONEUTRONCVRW2 "
        os.environ["DONEUTRONCVRW2"] = "1"
    if(opts.bubblechamber):
        configstring+=" -e DOFULLBUBBLETUNE "
        os.environ["DOFULLBUBBLETUNE"] = "1"

#    configstring+=" -e DOLESIM "
#    os.environ["DOLESIM"] = "1"

    mnvRelease = os.environ["MINERVA_RELEASE"]
    mnvRelease = mnvRelease[ :3]
    print mnvRelease
    if(mnvRelease == "v10" ):
        gccstring= "x86_64-slc6-gcc44-opt"
    if(mnvRelease == "v20" or mnvRelease=="v21"):
        gccstring= "x86_64-slc6-gcc49-opt"
        singularity = "--append_condor_requirements="+"'(TARGET.HAS_SINGULARITY=?=true)'"+" -l"+" '+SingularityImage"+'=\\"/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-sl6:latest\\"'+"'"
    if(mnvRelease == "v22"):
        gccstring= "x86_64-slc7-gcc49-opt"
        singularity = ""

    cmd = "jobsub_submit --group=minerva --cmtconfig %s %s --resource-provides=usage_model=DEDICATED,OPPORTUNISTIC --role=Analysis --subgroup=highpriorityanalysis2 --expected-lifetime 172800 --memory %dMB --disk 25GB %s --lines '+FERMIHTC_AutoRelease=True' --lines '+FERMIHTC_GraceMemory=8048' -f %s/myareatar_%s.tar.gz -d HISTS %s -r %s -i /cvmfs/minerva.opensciencegrid.org/minerva/software_releases/%s  file://%s/%s"%(gccstring, singularity,memory,configstring,opts.outdir,opts.tag,opts.outdir,os.environ["MINERVA_RELEASE"],os.environ["MINERVA_RELEASE"],os.environ["PWD"],wrapper_name)
    print cmd
    os.system(cmd)
    print "sleeping"
    time.sleep(5)


def FigureOutMem(xtype,ytype):

    binning = []
    binning.append(14)#0
    binning.append(16)
    binning.append(38)
    binning.append(28)
    binning.append(28)
    binning.append(32)#5
    binning.append(36)
    binning.append(32)
    binning.append(30)#8
    binning.append(4)#9
    binning.append(1)#10
    binning.append(1)#11
    binning.append(1)
    binning.append(1)
    binning.append(1)
    binning.append(1)
    binning.append(1)
    binning.append(32)#17
    binning.append(16)#18
    binning.append(14)#19
    binning.append(14)#20
    binning.append(11)


    totalbins = binning[xtype]*binning[ytype]
    #Formula based on memory scan 07/30/2020
    memory = 9*totalbins*totalbins+1600*totalbins+3000000 #calc done in KB
    return memory/1000#convert to MB!!


def createTarball(outdir,tag):
    tooldir = os.environ["CCQENUROOT"]
    basedir = "%s/../../"%(tooldir)
    #os.system("cp /pnfs/minerva/persistent/users/drut1186/ME_Transverse/Pub_v7_PtmuTKI_Mod_dpty_50MeVBinning_Attempt2/Transverse_CV/migration/myareatar_transverse.tar.gz %s/"%outdir)
    found = os.path.isfile("%s/myareatar_%s.tar.gz"%(outdir,tag))
    if(not found):
        cmd = "tar %s --exclude 'study_tools' --exclude 'Ana/Flux' -czf /minerva/app/users/$USER/myareatar_%s.tar.gz %s"%(exclude_string,tag,basedir)
#        cmd = "tar --exclude 'Ana/Flux' -czf /minerva/app/users/$USER/myareatar_%s.tar.gz %s"%(tag,basedir)
        print "Making tar",cmd
        os.system(cmd)
        cmd2 = "ifdh cp /minerva/app/users/$USER/myareatar_%s.tar.gz %s//myareatar_%s.tar.gz"%(tag,outdir,tag)
        print "Copying tar",cmd2
        os.system(cmd2)

def writeTarballProceedure(mywrapper,tag):
    #some uh magic to get the my_ccqenu setup using the submission setup... otherwise we don't know which one to setup on the grid node...
    myccqenu = os.environ["MY_CCQENU"]
    myversion = myccqenu.split("/")[-2]#Count from the end and skip the ana.
    print "I will be making the tarball upacking with this version"
    mywrapper.write("cd $CONDOR_DIR_INPUT\n")
    mywrapper.write("tar -xvzf myareatar_%s.tar.gz\n"%tag)
    mywrapper.write("cd Tools/ProductionScriptsLite/cmt\n")
    mywrapper.write("cmt config\n")
    mywrapper.write("source setup.sh\n")
    mywrapper.write("cd $CONDOR_DIR_INPUT\n")
    mywrapper.write("cd Ana/CCQENu/cmt/ \n")
    mywrapper.write("cmt config\n")
    mywrapper.write("source setup.sh\n")
    mywrapper.write("cd ../../%s/cmt/\n"%myversion)
    mywrapper.write("cmt config\n")
    mywrapper.write("source setup.sh\n")
    mywrapper.write("export LD_LIBRARY_PATH=$CCQENUROOT/ana_common/src:$LD_LIBRARY_PATH\n")
    #need to kill and relink our main so
#    mywrapper.write("rm $CCQENU_ANA/lib/libCCQENU.so\n")
#    mywrapper.write("ln -s $CCQENU_ANA/src/libCCQENU.so $CCQENU_ANA/lib/\n")
    mywrapper.write("cd $_CONDOR_SCRATCH_DIR\n")#go back home...


#This script will submit the CCQENu processing to the grid. 
#Output will need to land on dCache
#Need to create new directories each time

#options I need
#stage,multiplicity,sample
valid_stages = ["MuonSelectionHists","ProtonSelectionHists","MigrationMatrixHists","EffPurityHists","MichelQualityHistsImproved","ProtonEfficiencyStudy"]
valid_samples = ["Signal","MichelSideBand","BlobSideBand","MicBlobSideBand"]
valid_multiplicity = ["0","1","2"]
parser = OptionParser()
parser.add_option('--outdir', dest='outdir', help='Directory to write output to', default = "/pnfs/minerva/persistent/users/drut1186/default_analysis_loc/")
parser.add_option('--stage', dest='stage', help='Process type', default="NONE")
parser.add_option('--sample', dest='sample', help='Sample type', default="NONE")
parser.add_option('--playlist', dest='playlist', help='Playlist type', default="NONE")
parser.add_option('--multiplicity', dest='multiplicity', help='Track Multiplicity', default="0")
parser.add_option('--limitmc', dest='limitmc', help='Limit number of mc files', default="-1")
parser.add_option('--limitdata', dest='limitdata', help='Limit number of data files', default="-1")
parser.add_option('--iterations', dest='iterations', help="How many unfolding iterations", default="4")
parser.add_option('--migration_var', dest='migration_var', help="What variable do you want to plot against ptmu?", default="NoVar")
#configuration options
#pion tune, rpa, 2p2h tune (Phil tune), res rpa nieves, res rpa minos
parser.add_option('--piontune', dest='piontune', help='Do non-res pion tune', default=False, action="store_true")
parser.add_option('--rpa', dest='rpa', help='Do CCQE RPA tune', default=False, action="store_true")
parser.add_option('--2p2h', dest='do2p2h', help='Do 2p2h Phil tune', default=False, action="store_true")
parser.add_option('--resrpanieves', dest='resrpanieves', help='Do rpa on resonant pion, Nieves', default=False, action="store_true")
parser.add_option('--resrpaminos', dest='resrpaminos', help='Do rpa on resonant pion, MINOS', default=False, action="store_true")
parser.add_option('--zexpansion', dest='zexpansion', help="Do zexpansion", default=False, action="store_true")
parser.add_option('--minervalowq2', dest='minervalowq2', help="Do minervalowq2", default=False, action="store_true")
parser.add_option('--elasticfsi', dest='elasticfsi', help="Do elastic fsi", default=False, action="store_true")
parser.add_option('--absorptionfsi', dest='absorptionfsi', help="Do absorption fsi", default=False, action="store_true")
parser.add_option('--minoopion', dest='minoopion', help="Do MK model", default=False, action="store_true")
parser.add_option('--dis_ncteq', dest='dis_ncteq', help="Do DIS nCTEQ", default=False, action="store_true")
parser.add_option('--dis_ncteqnu', dest='dis_ncteqnu', help="Do DIS nCTEQnu", default=False, action="store_true")
parser.add_option('--dis_amu', dest='dis_amu', help="Do DIS AMU", default=False, action="store_true")
parser.add_option('--minervaq2qe', dest="minerva_q2qe", help="Do q2qe reweighting", default=False,action="store_true")
parser.add_option('--ptrecoil', dest="ptrecoil", help="Do pt recoil reweighting", default=False,action="store_true")
parser.add_option('--isinuwrolfg', dest="isi_nuwro_lfg", help="Do isi nuwro lfg reweighting", default=False,action="store_true")
parser.add_option('--isinuwrosf', dest="isi_nuwro_sf", help="Do isi nuwro sf reweighting", default=False,action="store_true")
parser.add_option('--nuclearscreen', dest="nuclear_screen", help="Do B.Koplievich reweight", default=False,action="store_true")
parser.add_option('--neutronCVRW', dest="neutronCVRW", help="Use the neutron CV weight",default=False,action="store_true")
parser.add_option('--bubblechamber', dest="bubblechamber", help="Use the full bubble chamber constraint weight",default=False,action="store_true")


#--bubblechamber
parser.add_option('--tag', dest='tag', help="Tag your release",default="default")

#TKI TKI config
parser.add_option('--xtype', dest='xtype', help="What is the enum for x", default="-1")
parser.add_option('--ytype', dest='ytype', help="What is the enum for y", default="-1")


(opts,args) = parser.parse_args()

if opts.stage not in valid_stages:
    print "Selected stage is not valid. Here are the valid options",valid_stages

if opts.sample not in valid_samples:
    print "Selected sample is not valid. Here are the valid options",valid_samples

if opts.multiplicity not in valid_multiplicity:
    print "Selected multiplicity is not valid. Here are the valid options",valid_multiplicity

if(not os.path.isdir(opts.outdir)):
#    os.mkdir(opts.outdir)
    os.system("mkdir -p %s"%(opts.outdir))

memory = 4900
if(opts.stage=="MigrationMatrixHists"):
    #500 uni, 3D
    memory = 7900
    #100 uni, 3D
    #memory = 5900
    if transverseMode:
#        memory = FigureOutMem(int(opts.xtype),int(opts.ytype))
        memory = 7900
    if inclusiveMode or IMDMode: memory = 5900
if(opts.stage=="MigrationMatrixHists_Spec"):
    #500 uni, 3D
    memory = 33900
#    memory = 45500
    #memory = 19000
    #100 uni, 3D
    #memory = 13900
if(opts.stage=="CrossSectionHists"):
    memory = 3900
if(opts.stage=="MuonSelectionHists"):
    #500 uni, 3D
    memory = 9900
    #100 uni, 3D
    #memory = 5900
    if transverseMode: memory = 3900
    if inclusiveMode or IMDMode: memory = 3900
if(opts.stage=="ProtonSelectionHists"):
    memory = 3900


nu_e_constraint = "1"
myplaylist = opts.playlist
if myplaylist=="minervame5A" or myplaylist.find("6")!=-1 : nu_e_constraint = "0"
#if inclusiveMode: nu_e_constraint = "0"

#Create wrapper
wrapper_name = "%s_%s_header_wrapper.sh"%(opts.stage,opts.playlist)
my_wrapper = open(wrapper_name,"w")
my_wrapper.write("#!/bin/sh\n")

createTarball(opts.outdir,opts.tag)
#this will unpack the tarball we just made above
writeTarballProceedure(my_wrapper,opts.tag)


mylines = []

##################
##Muon Selection##
##################
if(opts.stage=="MuonSelectionHists"):
    if not transverseMode:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MuonSelectionHists $CONDOR_DIR_HISTS/MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root %s %s %s %s %s %s >& $CONDOR_DIR_HISTS/MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.log\n"%(opts.multiplicity,opts.sample,opts.playlist,opts.playlist,opts.sample,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.limitdata,opts.multiplicity,opts.sample,opts.playlist))
    else:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MuonSelectionHists $CONDOR_DIR_HISTS/MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root %s %s %s %s %s %s %d %d >& $CONDOR_DIR_HISTS/MuonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s_%d_%d.log\n"%(opts.multiplicity,opts.sample,opts.playlist,opts.playlist,opts.sample,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.limitdata,int(opts.xtype),int(opts.ytype),opts.multiplicity,opts.sample,opts.playlist,int(opts.xtype),int(opts.ytype))) 
##################
##MigrationHists##
##################
if(opts.stage=="MigrationMatrixHists"):
    if not transverseMode :#Non-transverse analyses
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzmu_%s.root %s %s %s %s pzmu %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzmu_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_q2_%s.root %s %s %s %s q2 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_q2_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_enu_%s.root %s %s %s %s enu %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_enu_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoil_inc_%s.root %s %s %s %s recoil_inc %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoil_inc_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoil_%s.root %s %s %s %s recoil %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoil_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoilPt_%s.root %s %s %s %s recoilPt %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_recoilPt_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
        if(inclusiveMode):
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_%s.root %s %s %s %s hadQ2 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_nu_hadQ2_%s.root %s %s %s %s nu_hadQ2 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_nu_hadQ2_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzmu_hadQ2_%s.root %s %s %s %s pzmu_hadQ2 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzmu_hadQ2_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_W_hadQ2_%s.root %s %s %s %s W_hadQ2 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_W_hadQ2_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))

#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_x_%s.root %s %s %s %s hadQ2_x %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_x_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_y_%s.root %s %s %s %s hadQ2_y %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_hadQ2_y_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_x_y_%s.root %s %s %s %s x_y %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_x_y_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_q3_q0_%s.root %s %s %s %s q3_q0 %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_q3_q0_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
    else:
        if(opts.xtype=="-1" and opts.ytype=="-1"):
            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s_%s.root %s %s %s %s %s %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s_%s.log\n"%(opts.multiplicity,opts.migration_var,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.migration_var,opts.limitmc,opts.multiplicity,opts.migration_var,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dalphat_%s.root %s %s %s %s dalphat %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dalphat_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dphit_%s.root %s %s %s %s dphit %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dphit_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pn_%s.root %s %s %s %s pn %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pn_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dpt_%s.root %s %s %s %s dpt %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dpt_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dptx_%s.root %s %s %s %s dptx %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dptx_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dpty_%s.root %s %s %s %s dpty %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dpty_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_tp_%s.root %s %s %s %s tp %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_tp_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_ptheta_%s.root %s %s %s %s ptheta %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_ptheta_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
            
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signed_%s.root %s %s %s %s signed %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signed_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signeddalphat_%s.root %s %s %s %s signeddalphat %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signeddalphat_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signeddphit_%s.root %s %s %s %s signeddphit %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_signeddphit_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dthetaR_%s.root %s %s %s %s dthetaR %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dthetaR_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dthetaP_%s.root %s %s %s %s dthetaP %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dthetaP_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPR_%s.root %s %s %s %s dPR %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPR_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPP_%s.root %s %s %s %s dPP %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPP_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPRi_%s.root %s %s %s %s dPRi %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPRi_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
#            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPPi_%s.root %s %s %s %s dPPi %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_dPPI_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))

        else:
            mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s.root %s %s %s %s tkitki %s %d %d >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s_tkitki_%d_%d.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,int(opts.xtype),int(opts.ytype),opts.multiplicity,opts.playlist,int(opts.xtype),int(opts.ytype)))  

####################
##3D analysis spec##
####################
if(opts.stage=="MigrationMatrixHists_Spec"):
    if not transverseMode:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzptreco_%s.root %s %s %s %s pzptrec %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_pzptreco_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))
    else:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s.root %s %s %s %s tkitki_spec %s %d %d >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_%s_tkitki_%d_%d.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,int(opts.xtype),int(opts.ytype),opts.multiplicity,opts.playlist,int(opts.xtype),int(opts.ytype)))
#    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MigrationMatrixHists $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_enuproxyE_%s.root %s %s %s %s enuproxyE %s >& $CONDOR_DIR_HISTS/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-%s_enuproxyE_%s.log\n"%(opts.multiplicity,opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.multiplicity,opts.playlist))

##############
##Efficiency##
############## 
if(opts.stage=="EffPurityHists"):
    if not transverseMode:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/EffPurityHists $CONDOR_DIR_HISTS/EffPurity_MakeFlux-1_%s.root %s %s %s %s >& $CONDOR_DIR_HISTS/EffPurity_MakeFlux-1_%s.log\n"%(opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.limitmc,opts.playlist))
    else:
        mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/EffPurityHists $CONDOR_DIR_HISTS/EffPurity_MakeFlux-1_%s.root %s %s %s %s %d %d >& $CONDOR_DIR_HISTS/EffPurity_MakeFlux-1_%s_%d_%d.log\n"%(opts.playlist,opts.playlist,nu_e_constraint,nu_e_constraint,opts.limitmc,int(opts.xtype),int(opts.ytype),opts.playlist,int(opts.xtype),int(opts.ytype)))




####Misc
if(opts.stage=="MichelQualityHistsImproved"):
    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/MichelQualityHistsImproved $CONDOR_DIR_HISTS/MichelQualityHistsImproved_%s.root %s 0 %s >& $CONDOR_DIR_HISTS/MichelQualityHistsImproved-%s.log\n"%(opts.playlist,opts.playlist,opts.limitmc,opts.playlist))
if(opts.stage=="BlobQualityHists"):
    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/BlobQualityHists $CONDOR_DIR_HISTS/BlobQualityHists_%s.root %s 0 %s >& $CONDOR_DIR_HISTS/BlobQualityHists-%s.log\n"%(opts.playlist,opts.playlist,opts.limitmc,opts.playlist))

if(opts.stage=="CrossSectionHists"):
    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/CrossSectionHists $CONDOR_DIR_HISTS/CrossSection_3D_pzptrec_SpecialSampleIncluded.root $CONDOR_DIR_INPUT/MuonEventSelection_MakeFlux-1_Multiplicity-1_Sample-Signal_SpecialSampleIncluded.root $CONDOR_DIR_INPUT/MuonEventSelection_MakeFlux-1_Multiplicity-2_Sample-Signal_SpecialSampleIncluded.root $CONDOR_DIR_INPUT/SideBand3D_SpecialSampleIncluded.root $CONDOR_DIR_INPUT/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_pzptreco_SpecialSampleIncluded.root $CONDOR_DIR_INPUT/EffPurity_MakeFlux-1_SpecialSampleIncluded.root 4 1 1 5\n")

if(opts.stage=="ProtonEfficiencyStudy"):
    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/ProtonEfficiencyStudy $CONDOR_DIR_HISTS/ProtonEfficiencyStudy_%s.root %s >& $CONDOR_DIR_HISTS/ProtonEfficiencyStudy_%s.log\n"%(opts.playlist,opts.playlist,opts.playlist))

if(opts.stage=="ProtonSelectionHists"):
    mylines.append("/usr/bin/time --verbose $MY_CCQENU/make_hists/ProtonSelectionHists $CONDOR_DIR_HISTS/ProtonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.root %s %s %s %s %s %s >& $CONDOR_DIR_HISTS/ProtonEventSelection_MakeFlux-1_Multiplicity-%s_Sample-%s_%s.log\n"%(opts.multiplicity,opts.sample,opts.playlist,opts.playlist,opts.sample,nu_e_constraint,opts.multiplicity,opts.limitmc,opts.limitdata,opts.multiplicity,opts.sample,opts.playlist))

my_wrapper.close()#Close the base file, now add the last line

for l in mylines:
    wrapper_name_header = "%s_%s_header_wrapper.sh"%(opts.stage,opts.playlist)
    wrapper_name_final = "%s_%s_wrapper.sh"%(opts.stage,opts.playlist)
    mywrapper_head = open(wrapper_name_header).readlines()
    mywrapper_final = open(wrapper_name_final,"w")
    for a in mywrapper_head:
        mywrapper_final.write(a)
    mywrapper_final.write(l)
    mywrapper_final.close()
    os.system("tail -n 1 %s"%(wrapper_name_final))
    submitJob(opts,wrapper_name_final,memory)

#
#else:
#    cmd = ""
#    if not transverseMode:
#        cmd ="jobsub_submit --group=minerva --cmtconfig %s %s --resource-provides=usage_model=DEDICATED,OPPORTUNISTIC --role=Analysis --subgroup=highpriorityanalysis2 --expected-lifetime 48h --memory %dMB --disk 25GB %s --lines '+FERMIHTC_AutoRelease=True' --lines '+FERMIHTC_GraceMemory=4048' -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/MuonEventSelection_MakeFlux-1_Multiplicity-1_Sample-Signal_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/MuonEventSelection_MakeFlux-1_Multiplicity-2_Sample-Signal_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/EffPurity_MakeFlux-1_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_pzptreco_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/SideBand3D_SpecialSampleIncluded.root -f %s/myareatar_%s.tar.gz -d HISTS %s -r %s -i /cvmfs/minerva.opensciencegrid.org/minerva/software_releases/%s  file://%s/%s"%(gccstring, singularity,memory,configstring,opts.outdir,opts.tag,opts.outdir,os.environ["MINERVA_RELEASE"],os.environ["MINERVA_RELEASE"],os.environ["PWD"],wrapper_name)
#    else:
#        "jobsub_submit --group=minerva --cmtconfig %s %s --resource-provides=usage_model=DEDICATED,OPPORTUNISTIC --role=Analysis --subgroup=highpriorityanalysis2 --expected-lifetime 48h --memory %dMB --disk 25GB %s  --lines '+FERMIHTC_AutoRelease=True' --lines '+FERMIHTC_GraceMemory=8048' -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/MuonEventSelection_MakeFlux-1_Multiplicity-1_Sample-Signal_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/MuonEventSelection_MakeFlux-1_Multiplicity-2_Sample-Signal_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/EffPurity_MakeFlux-1_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/Migration_MakeFlux-1_ApplyFlux-1_Multiplicity-0_pzptreco_SpecialSampleIncluded.root -f /pnfs/minerva/persistent/users/drut1186/PayloadCrossSectionHists/SideBand3D_SpecialSampleIncluded.root -f %s/myareatar_%s.tar.gz -d HISTS %s -r %s -i /cvmfs/minerva.opensciencegrid.org/minerva/software_releases/%s  file://%s/%s"%(gccstring, singularity,memory,configstring,opts.outdir,opts.tag,opts.outdir,os.environ["MINERVA_RELEASE"],os.environ["MINERVA_RELEASE"],os.environ["PWD"],wrapper_name)
#    print cmd
#    os.system(cmd)
#print "Sleeping"
#time.sleep(2)
