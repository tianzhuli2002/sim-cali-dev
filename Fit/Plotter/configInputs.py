class Variable:
    # Members
    m_name = ''
    m_xLabel = ''
    m_plotLabel = ''
    m_histoName = ''
    m_type = 'VALIDATION'
    m_rebin = 1

    # Constructor
    def __init__(self, name : str, xLabel : str, plotLabel : str, histoName : str, type : str, rebin : int = 1):
        self.m_name = name
        self.m_xLabel = xLabel
        self.m_plotLabel = plotLabel
        self.m_histoName = histoName
        # Check type is either VALIDATION or SIGNAL or BACKGROUND
        if type not in ['VALIDATION','SIGNAL','BACKGROUND']:
            print('ERROR: Type must be either VALIDATION, SIGNAL or BACKGROUND')
            print('ERROR: Type = ',type, 'is not valid.')
            exit(1)
        self.m_type = type
        self.m_rebin = rebin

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

# Define list of samples:
samples = [
    Sample('data','data.root',41,41,'DATA'),
    Sample('ttbar','ttbar.root',51,51,'SIGNAL'),
    Sample('ttbar_other','ttbar_other.root',55,55,'BACKGROUND'),
    Sample('W_jets','W_jets.root',41,41,'BACKGROUND'),
    Sample('Z_jets','Z_jets.root',31,31,'BACKGROUND'),
    Sample('diboson','diboson.root',21,21,'BACKGROUND'),
    Sample('single_top','single_top.root',11,11,'BACKGROUND'),
]

# Define the list of variables to plot
variables = [
  # B_ENHANCED
  #Variable('B_ENHANCED_SV_TOPLEP','SV Mass j-TopLep [MeV]', 'b-enh. tagged', 'NOSYS/jet_topLep_SV_mass_Electron_basic_klf_3jet', 'VALIDATION'),
  #Variable('B_ENHANCED_SV_TOPHAD','SV Mass j-TopHad [MeV]', 'b-enh. tagged', 'NOSYS/jet_topHad_SV_mass_Electron_basic_klf_3jet', 'VALIDATION'),
  #Variable('B_ENHANCED_SV_W1','SV Mass j-W1 [MeV]', 'b-enh. tagged', 'NOSYS/jet_W1_SV_mass_Electron_basic_klf_3jet', 'VALIDATION'),
  #Variable('B_ENHANCED_SV_W2','SV Mass j-W2 [MeV]', 'b-enh. tagged', 'NOSYS/jet_W2_SV_mass_Electron_basic_klf_3jet', 'VALIDATION'),
  Variable('B_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'b-enh. tagged', 'NOSYS/three_jet_mass_Electron_basic_klf_3jet', 'SIGNAL', 4),
  Variable('B_ENHANCED_GN2_J1','GN2 Score j1', 'b-enh. tagged', 'NOSYS/jet1_GN2Score_Electron_basic_klf_3jet', 'VALIDATION', 5),
  Variable('B_ENHANCED_GN2_J2','GN2 Score j2', 'b-enh. tagged', 'NOSYS/jet2_GN2Score_Electron_basic_klf_3jet', 'VALIDATION', 5),
  Variable('B_ENHANCED_GN2_J3','GN2 Score j3', 'b-enh. tagged', 'NOSYS/jet3_GN2Score_Electron_basic_klf_3jet', 'VALIDATION', 5),
  Variable('B_ENHANCED_GN2_J4','GN2 Score j4', 'b-enh. tagged', 'NOSYS/jet4_GN2Score_Electron_basic_klf_3jet', 'VALIDATION', 5),
  Variable('B_ENHANCED_EL_PT','pT(e) [GeV]', 'b-enh. tagged', 'NOSYS/el_pt_Electron_basic_klf_3jet', 'VALIDATION'),
  Variable('B_ENHANCED_EL_MT','mT(e) [GeV]', 'b-enh. tagged', 'NOSYS/el_transMass_Electron_basic_klf_3jet', 'VALIDATION'),
  Variable('B_ENHANCED_KLF_LLH','KLF LLH', 'b-enh. tagged', 'NOSYS/KLFitter_llh_Electron_basic_klf_3jet', 'VALIDATION'),
  Variable('B_ENHANCED_MET','MET [GeV]', 'b-enh. tagged', 'NOSYS/met_met_Electron_basic_klf_3jet', 'VALIDATION'),
  # LC_ENHANCED
  #Variable('LC_ENHANCED_SV_TOPLEP','SV Mass j-TopLep [MeV]', 'lc-enh. tagged', 'NOSYS/jet_topLep_SV_mass_Muon_basic_klf_3jet', 'VALIDATION'),
  #Variable('LC_ENHANCED_SV_TOPHAD','SV Mass j-TopHad [MeV]', 'lc-enh. tagged', 'NOSYS/jet_topHad_SV_mass_Muon_basic_klf_3jet', 'VALIDATION'),
  #Variable('LC_ENHANCED_SV_W1','SV Mass j-W1 [MeV]', 'lc-enh. tagged', 'NOSYS/jet_W1_SV_mass_Muon_basic_klf_3jet', 'VALIDATION'),
  #Variable('LC_ENHANCED_SV_W2','SV Mass j-W2 [MeV]', 'lc-enh. tagged', 'NOSYS/jet_W2_SV_mass_Muon_basic_klf_3jet', 'VALIDATION'),
  Variable('LC_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'lc-enh. tagged', 'NOSYS/three_jet_mass_Muon_basic_klf_3jet', 'SIGNAL', 4),
  Variable('LC_ENHANCED_GN2_J1','GN2 Score j1', 'lc-enh. tagged', 'NOSYS/jet1_GN2Score_Muon_basic_klf_3jet', 'VALIDATION', 5),
  Variable('LC_ENHANCED_GN2_J2','GN2 Score j2', 'lc-enh. tagged', 'NOSYS/jet2_GN2Score_Muon_basic_klf_3jet', 'VALIDATION', 5),
  Variable('LC_ENHANCED_GN2_J3','GN2 Score j3', 'lc-enh. tagged', 'NOSYS/jet3_GN2Score_Muon_basic_klf_3jet', 'VALIDATION', 5),
  Variable('LC_ENHANCED_GN2_J4','GN2 Score j4', 'lc-enh. tagged', 'NOSYS/jet4_GN2Score_Muon_basic_klf_3jet', 'VALIDATION', 5),
  Variable('LC_ENHANCED_MU_PT','pT(mu) [GeV]', 'lc-enh. tagged', 'NOSYS/mu_pt_Muon_basic_klf_3jet', 'VALIDATION'),
  Variable('LC_ENHANCED_MU_MT','mT(mu) [GeV]', 'lc-enh. tagged', 'NOSYS/mu_transMass_Muon_basic_klf_3jet', 'VALIDATION'),
  Variable('LC_ENHANCED_KLF_LLH','KLF LLH', 'lc-enh. tagged', 'NOSYS/KLFitter_llh_Muon_basic_klf_3jet', 'VALIDATION'),
  Variable('LC_ENHANCED_MET','MET [GeV]', 'lc-enh. tagged', 'NOSYS/met_met_Muon_basic_klf_3jet', 'VALIDATION'),
]

CreateNormFactorsFor = {"ttbar":{'NormFactor':'SFttbar','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}
                        ,"W_jets":{'NormFactor':'SFWjets','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}