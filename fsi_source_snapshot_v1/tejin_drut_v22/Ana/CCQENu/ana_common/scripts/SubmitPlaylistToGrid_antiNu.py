import os,sys,time
from optparse import OptionParser
import datetime
def createTarball(outdir,tag):
    tooldir = os.environ["CCQENUROOT"]
    basedir = "%s/../../"%(tooldir)
    found = os.path.isfile("%s/myareatar_%s.tar.gz"%(outdir,tag))
    if(not found):
        cmd = "tar -czf /minerva/app/users/$USER/myareatar_%s.tar.gz %s"%(tag,basedir)
        print "Making tar",cmd
        os.system(cmd)
        cmd2 = "cp /minerva/app/users/$USER/myareatar_%s.tar.gz %s/"%(tag,outdir)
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



#valid stages for the anti neutrinos

valid_stages=["RecoilEnergy","ScaleFactor","PTPZ","MigrationMatrix","EffXPurity","PTPZ_SideBand"]
avail_playlists=["minervame5A","minervame6A","minervame6B"]

############################################################################################
"""
explanation on the valid stages
RecoilEnergy--> The distribution of non vertex recoil energy in different ptpz super bins. The output of this is used to calculate the scale factor of the background.

ScaleFactor -->This is a 3 step process of (1) creating a root file and filling the CV bkg scale factor (2) filling scale factor 
for each Vertical error bands and (3) filling scale factor for  each lateral error bands. It is done in 3 step because of the amount of memory it consumes. For each lateral and vertical error bands, the python script is run individually.

PTPZ Distribution --> Basically the raw distributions of CCQELike Events as a function of PT and PZ

PTPZ_SideBand -->Trial for now but trying to look at the sample that didn't pass my Signal Cut

MigrationMatrix -->Migration Matrix in PTPZ and Q2PT distributions for now..
EffXPurity -->Efficiency and Purity Histograms.....
"""
############################################################################################

valid_samples = ["Signal"] #Only Signal is for anti neutrinos

valid_multiplicity = ["0","1","2","-1"]
#multiplicity doesnt matter right now But in the long run I might need to add the multiplicity...
usage = "usage: %prog[opts]"
parser = OptionParser(usage=usage)
parser.add_option('--outdir', dest='outdir', help='Directory to write output to', default = "/pnfs/minerva/persistent/users/bashyal8/default_analysis_loc/")
parser.add_option('--stage', dest='stage', help='Process type', default="NONE")
parser.add_option('--sample', dest='sample', help='Sample type', default="NONE")
parser.add_option('--playlist', dest='playlist', help='Playlist type', default="NONE")
parser.add_option('--multiplicity', dest='multiplicity', help='Track Multiplicity', default="0")
parser.add_option('--limitmc', dest='limitmc', help='Limit number of mc files', default="-1")
parser.add_option('--limitdata', dest='limitdata', help='Limit number of data files', default="-1")
parser.add_option('--iterations', dest='iterations', help="How many unfolding iterations", default="4")
####################################################################################################
#The stage ScaleFactor needs the recoil energy distribution file as an input

parser.add_option('--recoil_file',dest='recoil_file',help='Recoil energy file (input) for Bkg Scale factor',default="NA")
################################################################################################
#############################################################################################
#configuration options
#pion tune, rpa, 2p2h tune (Phil tune), res rpa nieves, res rpa minos
##############################################################################################
parser.add_option('--piontune', dest='piontune', help='Do non-res pion tune', default=False, action="store_true")
parser.add_option('--rpa', dest='rpa', help='Do CCQE RPA tune', default=False, action="store_true")
parser.add_option('--2p2h', dest='do2p2h', help='Do 2p2h Phil tune', default=False, action="store_true")
parser.add_option('--resrpanieves', dest='resrpanieves', help='Do rpa on resonant pion, Nieves', default=False, action="store_true")
parser.add_option('--lowq2',dest='lowq2',help='Apply the low Q2 supression',default=False,action="store_true")
parser.add_option('--CV',dest='CV',help="Do piontune+CCQERPA+2p2hTune-->MnvGENIEv1",default=False,action="store_true")
parser.add_option('--CV2',dest='CV2',help="Do piontune+CCQERPA+2p2hTune+MnvLowQ2-->MnvGENIEv2",default=False,action="store_true")
parser.add_option('--resrpaminos', dest='resrpaminos', help='Do rpa on resonant pion, MINOS', default=False, action="store_true")
parser.add_option('--tag', dest='tag', help="Tag your release",default="tag_")
parser.add_option('--mail',dest='mail',help="Want mail after job completion or failure",default=False,action="store_true")
parser.add_option('--sametar',dest='sametar',help="Recycle the same tar file for jobsubmission",default=False,action="store_true")
parser.add_option('--tarfilename',dest='tarfilename',help='Name of the tarfile you want to use',default="NA")
parser.add_option('--notimestamp',dest='notimestamp',help='Flag to TURN OFF time stamp in the tag',default=False,action="store_true")
############################################################################
#A note on tag...
#Always put tunes_timestamp 
#Anything else should be put by invoking "--tag"
############################################################################

#need to put the option of interactive as well...
parser.add_option('--interactive',dest='interactive',
                  help='Run it interactively or on grid',default=False,action="store_true")

(opts,args) = parser.parse_args()



################MAIL#############################
if opts.mail:
    print "############################################"
    print "You have opted to Get mails once the jobs are finished of failed."
    print "#############################################"
#################MAIL##############################

###############INTERACTIVE######################
if opts.interactive:
    print "###################################################"
    print "You have chosen to run this interactively ."
    print "###################################################"

##############################################
#here I want to put the tag scheme...
##############################################
tag_name = str(opts.tag)
time_stamp = int(time.time())

if opts.piontune:
    tag_name += "piontune_"

elif opts.rpa:
    tag_name += "rpa_"

elif opts.do2p2h:
    tag_name += "2p2h_"

elif opts.resrpanieves:
    tag_name += "resrpanieves_"

elif opts.CV:
    tag_name.replace("piontune_","")
    tag_name.replace("rpa_","")
    tag_name.replace("resrpanieves_","")
    tag_name.replace("lowq2_","")
    tag_name += "CV_"

elif opts.CV2:
    tag_name.replace("piontune_","")
    tag_name.replace("rpa_","")
    tag_name.replace("resrpanieves_","")
    tag_name.replace("lowq2_","")
    tag_name += "CV2_"
else:
    tag_name += "default_"

print "************************************************"
if not opts.notimestamp:
    tag_name += str(time_stamp)

print "***************************************************"

print "*****************************************************"
print "Tag for this version is ",tag_name
print "******************************************************"

temp_dir = " "
if not opts.interactive:
    temp_dir = "$_CONDOR_SCRATCH_DIR/"


output_dir=" "
if not opts.interactive:
    output_dir = "$CONDOR_DIR_HISTS/"

input_dir=" "
if not opts.interactive:
    input_dir = "$CONDOR_DIR_INPUT/"
if opts.stage not in valid_stages:
    print "Selected stage is not valid. Here are the valid options",valid_stages
    sys.exit()

if opts.sample not in valid_samples:
    print "Selected sample is not valid. Here are the valid options",valid_samples
    sys.exit()

if opts.multiplicity not in valid_multiplicity:
    print "Selected multiplicity is not valid. Here are the valid options",valid_multiplicity
    sys.exit()

if(not os.path.isdir(opts.outdir)):
    os.makedirs(opts.outdir)


memory = 2000
if(opts.stage=="RecoilEnergy"):
    memory = 2500
if (opts.stage=="PTPZ"):
    memory = 5500
if (opts.stage=="ScaleFactor"):
    memory = 2000
if (opts.stage=="MigrationMatrix"):
    memory = 7500
if (opts.stage=="EffXPurity"):
    memory = 2000
if (opts.stage=="PTPZ_SideBand"):
    memory==5500



#Create wrapper
wrapper_name = "%s_%s_wrapper.sh"%(opts.stage,opts.playlist)
my_wrapper = open(wrapper_name,"w")
my_wrapper.write("#!/bin/sh\n")
if (opts.sametar==False):
    createTarball(opts.outdir,tag_name)
else:
    tarname = str(opts.tarfilename)
    if not os.path.exists(opts.outdir+opts.tarfilename):
        print "Tar File "+opts.outdir+opts.tarfilename+" doesn't Exist!"
        sys.exit()
    #change the tag to the current one...
    cmd="cp "+opts.outdir+opts.tarfilename+" "+opts.outdir+"myareatar_"+tag_name+".tar.gz"
    os.system(cmd)

#this will unpack the tarball we just made above
writeTarballProceedure(my_wrapper,tag_name)

RecoilE_Bkg_output = "1DMERecoilE_BkgSubtraction_newbinning_Sample_"+tag_name+"_"+str(opts.playlist)+".root"
PTPZ_output = "PTPZ_"+tag_name+tag_name+str(opts.playlist)+".root"
PTPZ_SideBand_output = "SideBand_"+PTPZ_output
SF_output = "scale_factors_"+RecoilE_Bkg_output
Migration_output = "MigrationMatrix_"+tag_name+"_"+str(opts.playlist)+".root"
Recoil_Bkg_input = str(opts.recoil_file)
Recoil_Bkg_inputfile = os.path.basename(Recoil_Bkg_input)
EffXPurity_output = "EffXPurity_"+tag_name+"_"+str(opts.playlist)+".root"


if(opts.stage=="RecoilEnergy"):
    my_wrapper.write("$MY_CCQENU/make_hists/1DMERecoilE_BkgSubtraction_newbinning "+output_dir+RecoilE_Bkg_output+" "+str(opts.playlist))

#output of BKGSubtraction becomes input for bkgconstrain

if(opts.stage=="ScaleFactor"):
    if(Recoil_Bkg_input=="NA"):
        "You need to specify the input recoil file to carry out "+opts.stage+" Human "
        sys.exit()
    else:
        if not os.path.exists(Recoil_Bkg_input):
            print "Recoil File "+str(opts.recoil_file)+" doesn't exist. Give the real recoil file Human"
            sys.exit()
    my_wrapper.write("$MY_CCQENU/make_hists/1DMEBkgConstraint_ScaleFactorsHists_cheryl.py "+input_dir+RecoilE_Bkg_inputfile+" "+
                     output_dir+SF_output)
    #then need to run over the systematics...
    #output of 1MEBkgConstrain_ScaleFactorsHists_cheryl.py is scale_factors_"+RecoilE_Bkg_output
    #first argument scale_factor file
    #second argument recoil energy distribution file
    my_wrapper.write("$MY_CCQENU/make_hists/run_bkgconstrain_scripts.py "+output_dir+SF_output+" "+input_dir+RecoilE_Bkg_inputfile)

#Now the PTPZ distributions
if(opts.stage=="PTPZ"):                              
    my_wrapper.write("$MY_CCQENU/make_hists/1DMEPTPZ_beta "+output_dir+PTPZ_output+" "+str(opts.playlist))

#Now the PTPZ distributions
if(opts.stage=="PTPZ_SideBand"):                              
    my_wrapper.write("$MY_CCQENU/make_hists/1DMEPTPZ_SideBand "+output_dir+PTPZ_SideBand_output+" "+str(opts.playlist))

if(opts.stage=="MigrationMatrix"):
    my_wrapper.write("$MY_CCQENU/make_hists/MigrationMatrixHists_antinu_beta "+output_dir+Migration_output+" "+str(opts.playlist))

if(opts.stage=="EffXPurity"):
    my_wrapper.write("$MY_CCQENU/make_hists/EffXPurity_Antinu "+output_dir+EffXPurity_output+" "+str(opts.playlist))
my_wrapper.close()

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

if(opts.CV):
    configstring +=" -e DOPIONTUNE "
    os.environ["DOPIONTUNE"]="1"

    configstring +=" -e DOCCQERPA "
    os.environ["DOCCQERPA"]="1"

    configstring += " -e DO2P2HTUNE "
    os.environ["DO2P2HTUNE"]="1"

if(opts.CV2):
    configstring +=" -e DOPIONTUNE "
    os.environ["DOPIONTUNE"]="1"

    configstring +=" -e DOCCQERPA "
    os.environ["DOCCQERPA"]="1"

    configstring += " -e DO2P2HTUNE "
    os.environ["DO2P2HTUNE"]="1"

    configstring += "-e DOMINERVALOWQ2"
    os.environ["DOMINERVALOWQ2"]="1"
    
mnvRelease = os.environ["MINERVA_RELEASE"]
mnvRelease = mnvRelease[ :3]
print mnvRelease
if(mnvRelease == "v10" ):
    gccstring= "x86_64-slc6-gcc44-opt"
if(mnvRelease == "v20" or mnvRelease=="v21"):
    gccstring= "x86_64-slc6-gcc49-opt"

cmd = ""
if(opts.stage!="ScaleFactor"):
    cmd += "jobsub_submit --group=minerva " #Group of experiment
    cmd += "--cmtconfig "+gccstring+" " #Setup minerva soft release built with minerva configuration
    if opts.mail:
        cmd += "-M " #this option to make decide if you want the mail or not
    cmd += "--OS=SL6 " #Operating system
    #cmd += "--subgroup=Nightly " #This is only for high priority jobs
    cmd += "--resource-provides=usage_model=DEDICATED,OPPORTUNISTIC "
    cmd += "--role=Analysis "
    cmd += "--expected-lifetime 8h "
    cmd += "--memory "+str(memory)+"MB "
    cmd += configstring+" " #the environments for the tunes to bee applied
    cmd += "-f "+opts.outdir+"/myareatar_"+tag_name+".tar.gz "
    cmd += "-d HISTS "+str(opts.outdir)+" " #writable directory and path were outputs will be copied after the completion of the job
    cmd += "-i /cvmfs/minerva.opensciencegrid.org/minerva/software_releases/"+os.environ["MINERVA_RELEASE"]+" "
    cmd += "file://"+os.environ["PWD"]+"/"+wrapper_name
    
    print cmd
    if opts.interactive:
        print "Execute the command to run interactively "
    else:
        os.system(cmd)

else:
    if not os.path.exists(RecoilE_Bkg_input):
        print "Recoil Input file ",RecoilE_Bkg_input," doesnt exist"
        sys.exit()
    #Everything is same except one additional input file needs to be sent.
    cmd += "jobsub_submit --group=minerva --cmtconfig "+gccstring+" "
    cmd += "--cmtconfig "+gccstring+" " #Setup minerva soft release built with minerva configuration....
    if opts.mail:
        cmd += "-M "
    cmd += "--OS=SL6 "
    #cmd += "--subgroup=Nightly " #This is only for high priority jobs....
    cmd += "--resource-provides=usage_model=DEDICATED,OPPORTUNISTIC "
    cmd += "--role=Analysis "
    cmd += "--expected-lifetime 8h "
    cmd += "--memory "+str(memory)+"MB "
    cmd += configstring+" "
    cmd += "-f "+outputdir+"/myareatar_"+tag_name+".tar.gz"
    cmd += "-f "+RecoilE_Bkg_input
    cmd += "-d HISTS "+str(opts.outdir)+" " #writable directory and path were outputs will be copied after the completion of the job
    cmd += "-i /cvmfs/minerva.opensciencegrid.org/minerva/software_releases/"+os.environ["MINERVA_RELEASE"]+" "
    cmd += "file://"+os.environ["PWD"]+"/"+wrapper_name
    print cmd
    if opts.interactive:
        print "Execute the command to run interactively "
    else:
        os.system(cmd)

print "Deleting the app area tar..... "
os.system("rm -rf /minerva/app/users/$USER/myareatar_"+tag_name+".tar.gz")
print "Sleeping"

time.sleep(10)
