class Variable:
    # Members
    m_name = ''
    m_xLabel = ''
    m_plotLabel = ''
    m_histoName = ''
    m_type = 'VALIDATION'
    m_rebin = 1

    # Constructor
    def __init__(self, name : str, xLabel : str, plotLabel : str, histoName : str, type : str, logPlot : bool = False , rebin : int = 1, rebinning : list[float] = [], perBinNorm : float = -1):
        self.m_name = name
        self.m_xLabel = xLabel
        self.m_plotLabel = plotLabel
        self.m_histoName = histoName
        self.m_logPlot = logPlot
        # Check type is either VALIDATION or SIGNAL or BACKGROUND
        if type not in ['VALIDATION','SIGNAL','BACKGROUND']:
            print('ERROR: Type must be either VALIDATION, SIGNAL or BACKGROUND')
            print('ERROR: Type = ',type, 'is not valid.')
            exit(1)
        self.m_type = type
        # Check the rebinning options are passed correctly
        if rebin != 1 and rebinning != []:
            print('ERROR: Cannot pass both rebin and rebinning options')
            exit(1)
        self.m_rebin = rebin
        if rebinning != []:
            if perBinNorm == -1:
                print('ERROR: Must pass a normalisation per bin (perBinNorm) if rebinning is passed')
                exit(1)
            self.m_perBinNorm = perBinNorm
        self.m_rebinning = rebinning

class Sample: 
    # Members
    m_name = ''
    m_rootFile = ''
    m_fillColor = 22
    m_lineColor = 22
    m_type = ''    

    # Constructor
    def __init__(self, name : str, rootFile : str, fillColor : int, lineColor : int, type : str):
        self.m_name = name
        self.m_rootFile = rootFile
        self.m_fillColor = fillColor
        self.m_lineColor = lineColor
        # Check type is either DATA or MC
        if type not in ['DATA','SIGNAL','BACKGROUND']:
            print('ERROR: Type must be either DATA, SIGNAL or BACKGROUND')
            print('ERROR: Type = ',type, 'is not valid.')
            exit(1)
        self.m_type = type

import ROOT
# Define list of samples:
samples = [
    Sample('data','data_run2.root',41,41,'DATA'),
    Sample('ttbar_nonallhad','ttbar_nonallhad_run2.root',ROOT.kViolet-9,ROOT.kBlack,'SIGNAL'),
    Sample('ttbar_allhad','ttbar_allhad_run2.root',ROOT.kViolet-8,ROOT.kBlack,'BACKGROUND'),
    Sample('W_jets','W_jets_run2.root',ROOT.kGreen-10,ROOT.kBlack,'BACKGROUND'),
    Sample('Z_jets','Z_jets_run2.root',ROOT.kYellow-10,ROOT.kBlack,'BACKGROUND'),
    Sample('diboson','diboson_run2.root',ROOT.kRed-10,ROOT.kBlack,'BACKGROUND'),
    Sample('single_top','single_top_run2.root',ROOT.kCyan-10,ROOT.kBlack,'BACKGROUND'),
]

k = 1000.0
# Define the list of variables to plot
variables = [
  # B_ENHANCED
  Variable('B_ENHANCED_SV_TOPLEP','SV Mass j-TopLep [MeV]', 'b-enh. tagged', 'NOSYS/jet_topLep_SV_mass_Electron_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_TOPHAD','SV Mass j-TopHad [MeV]', 'b-enh. tagged', 'NOSYS/jet_topHad_SV_mass_Electron_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_W1','SV Mass j-W1 [MeV]', 'b-enh. tagged', 'NOSYS/jet_W1_SV_mass_Electron_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_W2','SV Mass j-W2 [MeV]', 'b-enh. tagged', 'NOSYS/jet_W2_SV_mass_Electron_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'b-enh. tagged', 'NOSYS/three_jet_mass_Electron_basic_final_B', 'SIGNAL', rebin=4),
  Variable('B_ENHANCED_GN2_J1','GN2 Score j1', 'b-enh. tagged', 'NOSYS/jet1_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J2','GN2 Score j2', 'b-enh. tagged', 'NOSYS/jet2_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J3','GN2 Score j3', 'b-enh. tagged', 'NOSYS/jet3_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J4','GN2 Score j4', 'b-enh. tagged', 'NOSYS/jet4_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_EL_PT','pT(e) [GeV]', 'b-enh. tagged', 'NOSYS/el_pt_Electron_basic_final_B_ptl', 'VALIDATION',rebinning=[25,35,45,55,65,75,100,125,150,200],perBinNorm=10),
  Variable('B_ENHANCED_EL_MT','mT(e) [GeV]', 'b-enh. tagged', 'NOSYS/el_transMass_Electron_basic_final_B_mtl', 'VALIDATION'),
  Variable('B_ENHANCED_KLF_LLH','KLF LLH', 'b-enh. tagged', 'NOSYS/KLFitter_llh_Electron_basic_final_B_klf', 'VALIDATION'),
  Variable('B_ENHANCED_MET','MET [MeV]', 'b-enh. tagged', 'NOSYS/met_met_Electron_basic_final_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k),
  # LC_ENHANCED
  Variable('LC_ENHANCED_SV_TOPLEP','SV Mass j-TopLep [MeV]', 'lc-enh. tagged', 'NOSYS/jet_topLep_SV_mass_Muon_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_TOPHAD','SV Mass j-TopHad [MeV]', 'lc-enh. tagged', 'NOSYS/jet_topHad_SV_mass_Muon_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_W1','SV Mass j-W1 [MeV]', 'lc-enh. tagged', 'NOSYS/jet_W1_SV_mass_Muon_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_W2','SV Mass j-W2 [MeV]', 'lc-enh. tagged', 'NOSYS/jet_W2_SV_mass_Muon_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'lc-enh. tagged', 'NOSYS/three_jet_mass_Muon_basic_final_B', 'SIGNAL', rebin=4),
  Variable('LC_ENHANCED_GN2_J1','GN2 Score j1', 'lc-enh. tagged', 'NOSYS/jet1_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J2','GN2 Score j2', 'lc-enh. tagged', 'NOSYS/jet2_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J3','GN2 Score j3', 'lc-enh. tagged', 'NOSYS/jet3_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J4','GN2 Score j4', 'lc-enh. tagged', 'NOSYS/jet4_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_MU_PT','pT(mu) [GeV]', 'lc-enh. tagged', 'NOSYS/mu_pt_Muon_basic_final_B_ptl', 'VALIDATION',rebinning=[25,35,45,55,65,75,100,125,150,200],perBinNorm=10),
  Variable('LC_ENHANCED_MU_MT','mT(mu) [GeV]', 'lc-enh. tagged', 'NOSYS/mu_transMass_Muon_basic_final_B_mtl', 'VALIDATION'),
  Variable('LC_ENHANCED_KLF_LLH','KLF LLH', 'lc-enh. tagged', 'NOSYS/KLFitter_llh_Muon_basic_final_B_klf', 'VALIDATION'),
  Variable('LC_ENHANCED_MET','MET [MeV]', 'lc-enh. tagged', 'NOSYS/met_met_Muon_basic_final_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k),
]

CreateNormFactorsFor = {"ttbar_nonallhad":{'NormFactor':'SFttbar','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}

if __name__=="__main__":
    print('This is a library of classes and functions. It cannot be run standalone.')