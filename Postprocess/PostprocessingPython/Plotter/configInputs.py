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
    Sample('data','data_run3.root',41,41,'DATA'),
    Sample('ttbar_nonallhad','ttbar_nonallhad_run3.root',ROOT.kViolet-9,ROOT.kBlack,'SIGNAL'),
    Sample('W_jets_Sherpa','W_jets_Sherpa_run3.root',ROOT.kGreen-10,ROOT.kBlack,'BACKGROUND'),
    Sample('Z_jets_Sherpa','Z_jets_Sherpa_run3.root',ROOT.kYellow-10,ROOT.kBlack,'BACKGROUND'),
    Sample('single_top','single_top_run3.root',ROOT.kCyan-10,ROOT.kBlack,'BACKGROUND'),
    Sample('diboson','diboson_run3.root',ROOT.kOrange-3,ROOT.kBlack,'BACKGROUND'),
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

# Keep the pre-fit suite tied to histograms retained by the current FastFrames
# production.  The older entries above remain as useful plot definitions for
# reference, but they are not active because those histograms are absent from
# every current Run-3 sample.
_CURRENT_VARIABLES = {
    'B_ENHANCED_SV_BLEP_HYPER',
    'B_ENHANCED_TOPLEP_PT',
    'B_ENHANCED_TOPLEP_PT_MORE_BINS',
    'B_ENHANCED_TOPHAD_PT',
    'B_ENHANCED_TOPHAD_PT_MORE_BINS',
    'LC_ENHANCED_W1_PT',
    'LC_ENHANCED_W2_PT',
    'LC_ENHANCED_W1_PT_MORE_BINS',
    'LC_ENHANCED_W2_PT_MORE_BINS',
}
variables = [variable for variable in variables if variable.m_name in _CURRENT_VARIABLES]
variables.extend([
    Variable('B_ENHANCED_PROBE_SCORE', 'HyPER probe score', 'b-enhanced',
             'NOSYS/Electron_basic_final_HyPER_B/probe_HyPER_score_Electron_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('B_ENHANCED_PROBE_MLB', 'm_{lb} [GeV]', 'b-enhanced',
             'NOSYS/Electron_basic_final_HyPER_B/probe_HyPER_m_lb_Electron_basic_final_HyPER_B',
             'VALIDATION'),
    Variable('B_ENHANCED_BLEP_GN2', 'GN2 score j(bLep)', 'b-enhanced',
                 'NOSYS/Electron_basic_final_HyPER_B/probe_HyPER_GN2_b_discriminant_Electron_basic_final_HyPER_B',
                 'VALIDATION',
    rebinning=[-10,-9.5,-9,-8.5,-8,-7.5,-7,-6.5,-6,-5.5,-5,-4.5,-4,-3.75,-3.5,-3.25,-3,-2.75,-2.5,-2.25,-2,-1.5,-1,-0.5,0,0.5,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10],

                                  perBinNorm=0.5,
),
    Variable('B_ENHANCED_BHAD_GN2', 'GN2 score j(bHad)', 'b-enhanced',
             'NOSYS/Electron_basic_final_HyPER_B/jet_bHad_HyPER_GN2_discriminant_Electron_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('B_ENHANCED_WMIN_GN2', 'minimum W-jet GN2 score', 'b-enhanced',
             'NOSYS/Electron_basic_final_HyPER_B/min_W_HyPER_GN2_discriminant_Electron_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('B_ENHANCED_WMAX_GN2', 'maximum W-jet GN2 score', 'b-enhanced',
             'NOSYS/Electron_basic_final_HyPER_B/max_W_HyPER_GN2_discriminant_Electron_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('LC_ENHANCED_AVG_W_SV', 'average W-jet SV mass [MeV]', 'lc-enhanced',
             'NOSYS/Muon_basic_final_HyPER_B/average_SV_mass_Wjets_HyPER_Muon_basic_final_HyPER_B',
             'VALIDATION', rebinning=[-1000, 0, 500, 1000, 1500, 2000, 2500,
                                      3000, 4000, 5000, 6000], perBinNorm=500),
    Variable('LC_ENHANCED_W1_SCORE', 'HyPER score W1', 'lc-enhanced',
             'NOSYS/Muon_basic_final_HyPER_B/probe_W1_HyPER_score_Muon_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('LC_ENHANCED_W2_SCORE', 'HyPER score W2', 'lc-enhanced',
             'NOSYS/Muon_basic_final_HyPER_B/probe_W2_HyPER_score_Muon_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('LC_ENHANCED_WMIN_GN2', 'minimum W-jet GN2 score', 'lc-enhanced',
             'NOSYS/Muon_basic_final_HyPER_B/probe_W_min_GN2_Muon_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
    Variable('LC_ENHANCED_WMAX_GN2', 'maximum W-jet GN2 score', 'lc-enhanced',
             'NOSYS/Muon_basic_final_HyPER_B/probe_W_max_GN2_Muon_basic_final_HyPER_B',
             'VALIDATION', rebin=5),
])

# BEGIN TTBAR FLAVOUR DIAGNOSTICS
# Consumed only by plotFlavourDiagnostics.py.  The standard ``samples`` and
# ``variables`` lists remain unchanged.

class FlavourVariable(Variable):
    def __init__(
        self,
        name,
        xLabel,
        plotLabel,
        histoName,
        type,
        *,
        sampleGroup,
        logPlot=False,
        rebin=1,
        rebinning=None,
        perBinNorm=-1,
        referenceLines=(),
    ):
        super().__init__(
            name,
            xLabel,
            plotLabel,
            histoName,
            type,
            logPlot=logPlot,
            rebin=rebin,
            rebinning=list(rebinning or []),
            perBinNorm=perBinNorm,
        )
        self.m_sampleGroup = sampleGroup
        self.m_referenceLines = tuple(referenceLines)


_FLAVOUR_AUXILIARY_SAMPLES = [
    Sample('data', 'data_run3.root', 41, 41, 'DATA'),
    Sample('W_jets_Sherpa', 'W_jets_Sherpa_run3.root', ROOT.kGreen - 10, ROOT.kBlack, 'BACKGROUND'),
    Sample('Z_jets_Sherpa', 'Z_jets_Sherpa_run3.root', ROOT.kYellow - 10, ROOT.kBlack, 'BACKGROUND'),
    Sample('single_top', 'single_top_run3.root', ROOT.kCyan - 10, ROOT.kBlack, 'BACKGROUND'),
    Sample('diboson', 'diboson_run3.root', ROOT.kOrange - 3, ROOT.kBlack, 'BACKGROUND'),
]


def _truth_sample(name, filename, colour):
    # Use BACKGROUND so all truth components are stacked into the total MC.
    return Sample(name, filename, colour, ROOT.kBlack, 'BACKGROUND')


flavourSampleGroups = {
    'electron_flavour': [
        _truth_sample('ttbar_b', 'ttbar_nonallhad_electron_b_run3.root', ROOT.kBlue + 1),
        _truth_sample('ttbar_c', 'ttbar_nonallhad_electron_c_run3.root', ROOT.kGreen + 2),
        _truth_sample('ttbar_l', 'ttbar_nonallhad_electron_l_run3.root', ROOT.kOrange + 1),
        _truth_sample('ttbar_other', 'ttbar_nonallhad_electron_other_run3.root', ROOT.kGray + 1),
        *_FLAVOUR_AUXILIARY_SAMPLES,
    ],
    'electron_wp100_flavour': [
        _truth_sample('ttbar_b', 'ttbar_nonallhad_electron_wp100_b_run3.root', ROOT.kBlue + 1),
        _truth_sample('ttbar_c', 'ttbar_nonallhad_electron_wp100_c_run3.root', ROOT.kGreen + 2),
        _truth_sample('ttbar_l', 'ttbar_nonallhad_electron_wp100_l_run3.root', ROOT.kOrange + 1),
        _truth_sample('ttbar_other', 'ttbar_nonallhad_electron_wp100_other_run3.root', ROOT.kGray + 1),
        *_FLAVOUR_AUXILIARY_SAMPLES,
    ],
    'muon_flavour': [
        _truth_sample('ttbar_ll', 'ttbar_nonallhad_muon_ll_run3.root', ROOT.kOrange + 1),
        _truth_sample('ttbar_lc', 'ttbar_nonallhad_muon_lc_run3.root', ROOT.kGreen),
        _truth_sample('ttbar_cl', 'ttbar_nonallhad_muon_cl_run3.root', ROOT.kGreen + 1),
        _truth_sample('ttbar_cc', 'ttbar_nonallhad_muon_cc_run3.root', ROOT.kGreen + 3),
        _truth_sample('ttbar_lb', 'ttbar_nonallhad_muon_lb_run3.root', ROOT.kAzure - 4),
        _truth_sample('ttbar_bl', 'ttbar_nonallhad_muon_bl_run3.root', ROOT.kAzure - 2),
        _truth_sample('ttbar_cb', 'ttbar_nonallhad_muon_cb_run3.root', ROOT.kAzure),
        _truth_sample('ttbar_bc', 'ttbar_nonallhad_muon_bc_run3.root', ROOT.kAzure + 2),
        _truth_sample('ttbar_bb', 'ttbar_nonallhad_muon_bb_run3.root', ROOT.kBlue + 3),
        _truth_sample('ttbar_other', 'ttbar_nonallhad_muon_other_run3.root', ROOT.kGray + 1),
        *_FLAVOUR_AUXILIARY_SAMPLES,
    ],
}

_FINE_GN2_EDGES = [
    -10, -9.5, -9, -8.5, -8, -7.5, -7, -6.5, -6, -5.5,
    -5, -4.5, -4, -3.75, -3.5, -3.25, -3, -2.75, -2.5,
    -2.25, -2, -1.75, -1.5, -1.34,
]

flavourDiagnosticVariables = [
    FlavourVariable(
        'B_ENHANCED_BLEP_GN2_FLAVOUR',
        'GN2 score j(bLep)',
        'Electron b-enhanced, inclusive',
        'NOSYS/Electron_basic_final_HyPER_B/probe_HyPER_GN2_b_discriminant_Electron_basic_final_HyPER_B',
        'VALIDATION',
        sampleGroup='electron_flavour',
        rebinning=[-10, -9, -8, -7, -6, -5, -4, -3.5, -3, -2.5, -2, -1.5, -1, -0.5, 0, 1, 2, 3, 4, 5, 6, 8, 10],
        perBinNorm=0.5,
        referenceLines=((-3.0, 'current split'), (-1.34, 'WP90')),
    ),
    FlavourVariable(
        'B_ENHANCED_BLEP_GN2_PCBT100_FLAVOUR',
        'GN2 score j(bLep)',
        'Electron b-enhanced, PCBT100',
        'NOSYS/Electron_basic_final_HyPER_B_passPCBTWP100/probe_HyPER_GN2_b_discriminant_Electron_basic_final_HyPER_B_passPCBTWP100',
        'VALIDATION',
        sampleGroup='electron_wp100_flavour',
        rebinning=_FINE_GN2_EDGES,
        perBinNorm=0.25,
        referenceLines=((-3.0, 'current split'), (-1.34, 'WP90')),
    ),
    FlavourVariable(
        'B_ENHANCED_BLEP_SV_PCBT100_FLAVOUR',
        'SV mass j(bLep) [MeV]',
        'Electron b-enhanced, PCBT100',
        'NOSYS/Electron_basic_final_HyPER_B_passPCBTWP100/jet_bLep_HyPER_SV_mass_Electron_basic_final_HyPER_B_passPCBTWP100',
        'VALIDATION',
        sampleGroup='electron_wp100_flavour',
        rebinning=[-1000, 0, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000],
        perBinNorm=500,
    ),
    FlavourVariable(
        'LC_ENHANCED_WMIN_GN2_FLAVOUR',
        'minimum W-jet GN2 score',
        'Muon light/charm-enhanced',
        'NOSYS/Muon_basic_final_HyPER_B/probe_W_min_GN2_Muon_basic_final_HyPER_B',
        'VALIDATION',
        sampleGroup='muon_flavour',
        rebin=5,
        referenceLines=((-1.34, 'WP90'), (-0.378, 'WP85'), (0.844, 'WP77')),
    ),
    FlavourVariable(
        'LC_ENHANCED_WMAX_GN2_FLAVOUR',
        'maximum W-jet GN2 score',
        'Muon light/charm-enhanced',
        'NOSYS/Muon_basic_final_HyPER_B/probe_W_max_GN2_Muon_basic_final_HyPER_B',
        'VALIDATION',
        sampleGroup='muon_flavour',
        rebin=5,
        referenceLines=((-1.34, 'WP90'), (-0.378, 'WP85'), (0.844, 'WP77')),
    ),
    FlavourVariable(
        'LC_ENHANCED_W1_PT_FLAVOUR',
        'pT(W1) [GeV]',
        'Muon light/charm-enhanced',
        'NOSYS/Muon_basic_final_HyPER_B/jet_W1_HyPER_pt_Muon_basic_final_HyPER_B',
        'VALIDATION',
        sampleGroup='muon_flavour',
        rebin=5,
    ),
    FlavourVariable(
        'LC_ENHANCED_W2_PT_FLAVOUR',
        'pT(W2) [GeV]',
        'Muon light/charm-enhanced',
        'NOSYS/Muon_basic_final_HyPER_B/jet_W2_HyPER_pt_Muon_basic_final_HyPER_B',
        'VALIDATION',
        sampleGroup='muon_flavour',
        rebin=5,
    ),
]
# END TTBAR FLAVOUR DIAGNOSTICS

CreateNormFactorsFor = {"ttbar_nonallhad":{'NormFactor':'SFttbar','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}

if __name__=="__main__":
    print('This is a library of classes and functions. It cannot be run standalone.')
