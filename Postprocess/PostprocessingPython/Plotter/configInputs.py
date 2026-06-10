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
    Sample('W_jets','W_jets_run2.root',ROOT.kGreen-10,ROOT.kBlack,'BACKGROUND'),
    Sample('Z_jets','Z_jets_run2.root',ROOT.kYellow-10,ROOT.kBlack,'BACKGROUND'),
    Sample('single_top','single_top_run2.root',ROOT.kCyan-10,ROOT.kBlack,'BACKGROUND'),
]

k = 1000.0
# Define the list of variables to plot
variables = [
  # B_ENHANCED KLF
#   Variable('B_ENHANCED_SV_BLEP_KLF',"SV Mass j(bLep) [MeV]", 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet_bLep_KLF_SV_mass_Electron_basic_final_KLF_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('B_ENHANCED_SV_BHAD_KLF','SV Mass j(bHad) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet_bHad_KLF_SV_mass_Electron_basic_final_KLF_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('B_ENHANCED_SV_W1_KLF','SV Mass j(W1) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet_W1_KLF_SV_mass_Electron_basic_final_KLF_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('B_ENHANCED_SV_W2_KLF','SV Mass j(W2) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet_W2_KLF_SV_mass_Electron_basic_final_KLF_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('B_ENHANCED_3JET_MASS_KLF','3-jet mass [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/three_jet_mass_Electron_basic_final_KLF_B', 'SIGNAL', rebin=4),
#   Variable('B_ENHANCED_GN2_J1_KLF','GN2 Score j1', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet1_GN2Score_Electron_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J2_KLF','GN2 Score j2', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet2_GN2Score_Electron_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J3_KLF','GN2 Score j3', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet3_GN2Score_Electron_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J4_KLF','GN2 Score j4', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B/jet4_GN2Score_Electron_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_EL_PT_KLF','p_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B_ptl/el_pt_Electron_basic_final_KLF_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
#   Variable('B_ENHANCED_EL_MT_KLF','m_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B_mtl/el_transMass_Electron_basic_final_KLF_B_mtl', 'VALIDATION',cutValues=[9]),
#   Variable('B_ENHANCED_KLF_LLH','KLF LLH', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B_klf/KLFitter_llh_Electron_basic_final_KLF_B_klf', 'VALIDATION', logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
#   Variable('B_ENHANCED_KLF_LLH_FM','KLF LLH', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B_klf_FM/KLFitter_llh_Electron_basic_final_KLF_B_klf_FM', 'VALIDATION', logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
#   Variable('B_ENHANCED_MET_KLF','MET [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_KLF_B_met/met_met_Electron_basic_final_KLF_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),
  
  # B_ENHANCED HyPER
    Variable('B_ENHANCED_SV_BLEP_HYPER',"SV Mass j(bLep) [MeV]", 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bLep_HyPER_SV_mass_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('B_ENHANCED_SV_BHAD_HYPER','SV Mass j(bHad) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bHad_HyPER_SV_mass_Electron_basic_final_HyPER_B', 'VALIDATION',rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('B_ENHANCED_SV_W1_HYPER','SV Mass j(W1) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_W1_HyPER_SV_mass_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('B_ENHANCED_SV_W2_HYPER','SV Mass j(W2) [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_W2_HyPER_SV_mass_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('B_ENHANCED_3JET_MASS_HYPER','3-jet mass [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/three_jet_mass_Electron_basic_final_HyPER_B', 'SIGNAL', rebin=4),
#   Variable('B_ENHANCED_GN2_J1_HYPER','GN2 Score j1', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet1_GN2Score_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J2_HYPER','GN2 Score j2', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet2_GN2Score_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J3_HYPER','GN2 Score j3', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet3_GN2Score_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
#   Variable('B_ENHANCED_GN2_J4_HYPER','GN2 Score j4', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet4_GN2Score_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_EL_PT_HYPER','p_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_ptl/el_pt_Electron_basic_final_HyPER_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
  Variable('B_ENHANCED_EL_MT_HYPER','m_{T}(e) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_mtl/el_transMass_Electron_basic_final_HyPER_B_mtl', 'VALIDATION',cutValues=[9]),
  Variable('B_ENHANCED_MET_HYPER','MET [MeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_met/met_met_Electron_basic_final_HyPER_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),
  Variable('B_ENHANCED_TOPLEP_SCORE_HYPER','HyPER Score TopLep', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_TopLep_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
  Variable('B_ENHANCED_TOPHAD_SCORE_HYPER','HyPER Score TopHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_TopHad_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
  Variable('B_ENHANCED_WHAD_SCORE_HYPER','HyPER Score WHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_WHad_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
#   Variable('B_ENHANCED_TOPLEP_SCORE_HYPER_MORE_BINS','HyPER Score TopLep', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_TopLep_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
#   Variable('B_ENHANCED_TOPHAD_SCORE_HYPER_MORE_BINS','HyPER Score TopHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_TopHad_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
#   Variable('B_ENHANCED_WHAD_SCORE_HYPER_MORE_BINS','HyPER Score WHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_WHad_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
  Variable('B_ENHANCED_HYPER_CLASS_SCORE','HyPER Class. Score', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_hyper/HyPER_class_score_Electron_basic_final_HyPER_B_hyper', 'VALIDATION',logPlot=True),
  Variable('B_ENHANCED_HYPER_CLASS_SCORE_nice','HyPER Class. Score', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_hyper/HyPER_class_score_Electron_basic_final_HyPER_B_hyper', 'VALIDATION',logPlot=True, rebin=4, cutValues=[2]),
  Variable('B_ENHANCED_HYPER_CLASS_SCORE_FM','HyPER Class. Score', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B_hyper_FM/HyPER_class_score_Electron_basic_final_HyPER_B_hyper_FM', 'VALIDATION',logPlot=True),
  Variable('B_ENHANCED_TOPLEP_PT','p_{T}(topLep) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bLep_HyPER_pt_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_TOPLEP_PT_MORE_BINS','p_{T}(topLep) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bLep_HyPER_pt_Electron_basic_final_HyPER_B', 'VALIDATION'),
  Variable('B_ENHANCED_TOPHAD_PT','p_{T}(topHad) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bHad_HyPER_pt_Electron_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('B_ENHANCED_TOPHAD_PT_MORE_BINS','p_{T}(topHad) [GeV]', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/jet_bHad_HyPER_pt_Electron_basic_final_HyPER_B', 'VALIDATION'),
  Variable('B_ENHANCED_mult3_SCORE_HYPER','HyPER Score TopLep*TopHad*WHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_mult3_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
  Variable('B_ENHANCED_sumMult2_SCORE_HYPER','HyPER Score TopLep*TopHad + TopLep*WHad + TopHad*WHad', 'b-enhanced', 'NOSYS/Electron_basic_final_HyPER_B/hyper_TtbarLJets_sumMult2_Score_Electron_basic_final_HyPER_B', 'VALIDATION',logPlot=True),



  # NON_ENHANCED HyPER
  Variable('NON_ENHANCED_EL_TOPLEP_PT','p_{T}(topLep) [GeV]', 'non-enhanced', 'NOSYS/Electron_basic_final_HyPER/jet_bLep_HyPER_pt_Electron_basic_final_HyPER', 'VALIDATION', rebin=5),
  Variable('NON_ENHANCED_EL_TOPHAD_PT','p_{T}(topHad) [GeV]', 'non-enhanced', 'NOSYS/Electron_basic_final_HyPER/jet_bHad_HyPER_pt_Electron_basic_final_HyPER', 'VALIDATION', rebin=5),

  # LC_ENHANCED KLF
#   Variable('LC_ENHANCED_SV_BLEP_KLF','SV Mass j(bLep) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet_bLep_KLF_SV_mass_Muon_basic_final_KLF_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('LC_ENHANCED_SV_BHAD_KLF','SV Mass j(bHad) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet_bHad_KLF_SV_mass_Muon_basic_final_KLF_B', 'VALIDATION',rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('LC_ENHANCED_SV_W1_KLF','SV Mass j(W1) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet_W1_KLF_SV_mass_Muon_basic_final_KLF_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('LC_ENHANCED_SV_W2_KLF','SV Mass j(W2) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet_W2_KLF_SV_mass_Muon_basic_final_KLF_B', 'VALIDATION',logPlot=True,rebinning=[-10,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
#   Variable('LC_ENHANCED_3JET_MASS_KLF','3-jet mass [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/three_jet_mass_Muon_basic_final_KLF_B', 'SIGNAL', rebin=4),
#   Variable('LC_ENHANCED_GN2_J1_KLF','GN2 Score j1', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet1_GN2Score_Muon_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('LC_ENHANCED_GN2_J2_KLF','GN2 Score j2', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet2_GN2Score_Muon_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('LC_ENHANCED_GN2_J3_KLF','GN2 Score j3', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet3_GN2Score_Muon_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('LC_ENHANCED_GN2_J4_KLF','GN2 Score j4', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B/jet4_GN2Score_Muon_basic_final_KLF_B', 'VALIDATION', rebin=5),
#   Variable('LC_ENHANCED_MU_PT_KLF','p_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B_ptl/mu_pt_Muon_basic_final_KLF_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
#   Variable('LC_ENHANCED_MU_MT_KLF','m_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B_mtl/mu_transMass_Muon_basic_final_KLF_B_mtl', 'VALIDATION',cutValues=[9]),
#   Variable('LC_ENHANCED_KLF_LLH','KLF LLH', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B_klf/KLFitter_llh_Muon_basic_final_KLF_B_klf', 'VALIDATION',logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
#   Variable('LC_ENHANCED_KLF_LLH_FM','KLF LLH', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B_klf_FM/KLFitter_llh_Muon_basic_final_KLF_B_klf_FM', 'VALIDATION',logPlot=True, rebinning=[-80, -78, -76, -74, -72, -70, -68, -66, -64, -62, -60, -58, -56, -54, -53, -52, -51, -50, -49, -48, -47, -46],perBinNorm=2,cutValues=[15]),
#   Variable('LC_ENHANCED_MET_KLF','MET [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_KLF_B_met/met_met_Muon_basic_final_KLF_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),

  # LC_ENHANCED HyPER
    Variable('LC_ENHANCED_SV_BLEP_HYPER','SV Mass j(bLep) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_bLep_HyPER_SV_mass_Muon_basic_final_HyPER_B', 'VALIDATION',rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('LC_ENHANCED_SV_BHAD_HYPER','SV Mass j(bHad) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_bHad_HyPER_SV_mass_Muon_basic_final_HyPER_B', 'VALIDATION',rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('LC_ENHANCED_SV_W1_HYPER','SV Mass j(W1) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W1_HyPER_SV_mass_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
    Variable('LC_ENHANCED_SV_W2_HYPER','SV Mass j(W2) [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W2_HyPER_SV_mass_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=0.5*k),
  Variable('LC_ENHANCED_3JET_MASS_HYPER','3-jet mass [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/three_jet_mass_Muon_basic_final_HyPER_B', 'SIGNAL', rebin=4),
  Variable('LC_ENHANCED_GN2_J1_HYPER','GN2 Score j1', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet1_GN2Score_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J2_HYPER','GN2 Score j2', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet2_GN2Score_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J3_HYPER','GN2 Score j3', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet3_GN2Score_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_GN2_J4_HYPER','GN2 Score j4', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet4_GN2Score_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_MU_PT_HYPER','p_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B_ptl/mu_pt_Muon_basic_final_HyPER_B_ptl', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=10,cutValues=[2]),
  Variable('LC_ENHANCED_MU_MT_HYPER','m_{T}(#mu) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B_mtl/mu_transMass_Muon_basic_final_HyPER_B_mtl', 'VALIDATION',cutValues=[9]),
  Variable('LC_ENHANCED_MET_HYPER','MET [MeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B_met/met_met_Muon_basic_final_HyPER_B_met', 'VALIDATION',rebinning=[20*k,30*k,40*k,50*k,60*k,70*k,80*k,100*k,125*k,150*k,200*k,300*k],perBinNorm=10*k,cutValues=[2]),
  Variable('LC_ENHANCED_TOPLEP_SCORE_HYPER','HyPER Score TopLep', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_TopLep_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
  Variable('LC_ENHANCED_TOPHAD_SCORE_HYPER','HyPER Score TopHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_TopHad_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
  Variable('LC_ENHANCED_WHAD_SCORE_HYPER','HyPER Score WHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_WHad_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True, rebin=5),
#   Variable('LC_ENHANCED_TOPLEP_SCORE_HYPER_MORE_BINS','HyPER Score TopLep', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_TopLep_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
#   Variable('LC_ENHANCED_TOPHAD_SCORE_HYPER_MORE_BINS','HyPER Score TopHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_TopHad_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
#   Variable('LC_ENHANCED_WHAD_SCORE_HYPER_MORE_BINS','HyPER Score WHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_WHad_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
  Variable('LC_ENHANCED_HYPER_CLASS_SCORE','HyPER Class. Score', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B_hyper/HyPER_class_score_Muon_basic_final_HyPER_B_hyper', 'VALIDATION',logPlot=True),
  Variable('LC_ENHANCED_HYPER_CLASS_SCORE_FM','HyPER Class. Score', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B_hyper_FM/HyPER_class_score_Muon_basic_final_HyPER_B_hyper_FM', 'VALIDATION',logPlot=True),
  Variable('LC_ENHANCED_TOPLEP_PT','p_{T}(topLep) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_bLep_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_TOPHAD_PT','p_{T}(topHad) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_bHad_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_W1_PT','p_{T}(W1) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W1_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5), 
  Variable('LC_ENHANCED_W2_PT','p_{T}(W2) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W2_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION', rebin=5),
  Variable('LC_ENHANCED_W1_PT_MORE_BINS','p_{T}(W1) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W1_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION'), 
  Variable('LC_ENHANCED_W2_PT_MORE_BINS','p_{T}(W2) [GeV]', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/jet_W2_HyPER_pt_Muon_basic_final_HyPER_B', 'VALIDATION'),
  Variable('LC_ENHANCED_mult3_SCORE_HYPER','HyPER Score TopLep*TopHad*WHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_mult3_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
  Variable('LC_ENHANCED_sumMult2_SCORE_HYPER','HyPER Score TopLep*TopHad + TopLep*WHad + TopHad*WHad', 'lc-enhanced', 'NOSYS/Muon_basic_final_HyPER_B/hyper_TtbarLJets_sumMult2_Score_Muon_basic_final_HyPER_B', 'VALIDATION',logPlot=True),
]

CreateNormFactorsFor = {"ttbar_nonallhad":{'NormFactor':'SFttbar','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}

if __name__=="__main__":
    print('This is a library of classes and functions. It cannot be run standalone.')