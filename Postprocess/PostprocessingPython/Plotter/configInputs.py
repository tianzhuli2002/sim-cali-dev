class Variable:
    # Members
    m_name = ''
    m_xLabel = ''
    m_plotLabel = ''
    m_histoName = ''
    m_type = 'VALIDATION'
    m_rebin = 1

    # Constructor
    def __init__(self, name : str, xLabel : str, plotLabel : str, histoName : str, type : str, logPlot : bool = False , rebin : int = 1, rebinning : list[float] = [], perBinNorm : float = -1, cutValues : list[float] = []):
        self.m_name = name
        self.m_xLabel = xLabel
        self.m_plotLabel = plotLabel
        self.m_histoName = histoName
        self.m_logPlot = logPlot
        self.m_cutValues = cutValues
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
  Variable('B_ENHANCED_SV_TOPLEP',"SV Mass j(TopLep) [MeV]", 'b-enhanced', 'NOSYS/jet_topLep_SV_mass_Electron_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_TOPHAD','SV Mass j(TopHad) [MeV]', 'b-enhanced', 'NOSYS/jet_topHad_SV_mass_Electron_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_W1','SV# Mass j(W1) [MeV]', 'b-enhanced', 'NOSYS/jet_W1_SV_mass_Electron_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_SV_W2','SV Mass j(W2) [MeV]', 'b-enhanced', 'NOSYS/jet_W2_SV_mass_Electron_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'b-enhanced', 'NOSYS/three_jet_mass_Electron_basic_final_B', 'SIGNAL', rebin=4),
  Variable('B_ENHANCED_GN2_J1','GN2 Score j1', 'b-enhanced', 'NOSYS/jet1_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J2','GN2 Score j2', 'b-enhanced', 'NOSYS/jet2_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J3','GN2 Score j3', 'b-enhanced', 'NOSYS/jet3_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_GN2_J4','GN2 Score j4', 'b-enhanced', 'NOSYS/jet4_GN2Score_Electron_basic_final_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_EL_PT','p_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/el_pt_Electron_basic_final_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
  Variable('B_ENHANCED_EL_MT','m_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/el_transMass_Electron_basic_final_B_mtl', 'VALIDATION',cutValues=[9]),
  Variable('B_ENHANCED_KLF_LLH','KLF LLH', 'b-enhanced', 'NOSYS/KLFitter_llh_Electron_basic_final_B_klf', 'VALIDATION', logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
  Variable('B_ENHANCED_MET','MET [MeV]', 'b-enhanced', 'NOSYS/met_met_Electron_basic_final_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),
  # LC_ENHANCED
  Variable('LC_ENHANCED_SV_TOPLEP','SV Mass j(TopLep) [MeV]', 'lc-enhanced', 'NOSYS/jet_topLep_SV_mass_Muon_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_TOPHAD','SV Mass j(TopHad) [MeV]', 'lc-enhanced', 'NOSYS/jet_topHad_SV_mass_Muon_basic_final_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_W1','SV Mass j(W1) [MeV]', 'lc-enhanced', 'NOSYS/jet_W1_SV_mass_Muon_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_SV_W2','SV Mass j(W2) [MeV]', 'lc-enhanced', 'NOSYS/jet_W2_SV_mass_Muon_basic_final_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_3JET_MASS','3-jet mass [GeV]', 'lc-enhanced', 'NOSYS/three_jet_mass_Muon_basic_final_B', 'SIGNAL', rebin=4),
  Variable('LC_ENHANCED_GN2_J1','GN2 Score j1', 'lc-enhanced', 'NOSYS/jet1_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J2','GN2 Score j2', 'lc-enhanced', 'NOSYS/jet2_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J3','GN2 Score j3', 'lc-enhanced', 'NOSYS/jet3_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J4','GN2 Score j4', 'lc-enhanced', 'NOSYS/jet4_GN2Score_Muon_basic_final_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_MU_PT','p_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/mu_pt_Muon_basic_final_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
  Variable('LC_ENHANCED_MU_MT','m_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/mu_transMass_Muon_basic_final_B_mtl', 'VALIDATION',cutValues=[9]),
  Variable('LC_ENHANCED_KLF_LLH','KLF LLH', 'lc-enhanced', 'NOSYS/KLFitter_llh_Muon_basic_final_B_klf', 'VALIDATION',logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
  Variable('LC_ENHANCED_MET','MET [MeV]', 'lc-enhanced', 'NOSYS/met_met_Muon_basic_final_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),
]

CreateNormFactorsFor = {"ttbar_nonallhad":{'NormFactor':'SFttbar','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}

if __name__=="__main__":
    print('This is a library of classes and functions. It cannot be run standalone.')