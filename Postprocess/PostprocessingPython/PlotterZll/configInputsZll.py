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
    # Z + jets flavours: increasingly lighter shades of blue
    #Sample('Sherpa', 'Zll_Z_jets_run3.root',
           #ROOT.kAzure-9, ROOT.kBlack, 'BACKGROUND'),
    Sample('Z + light-jet', 'Zll_basic_final_l.root',
           ROOT.kAzure-9, ROOT.kBlack, 'BACKGROUND'),

    Sample('Z + c-jet', 'Zll_basic_final_c.root',
           ROOT.kBlue-7, ROOT.kBlack, 'BACKGROUND'),

    Sample('Z + b-jet', 'Zll_basic_final_b.root',
           ROOT.kBlue+1, ROOT.kBlack, 'BACKGROUND'),

    # # Other backgrounds
    # Sample('diboson', 'Zll_VBS_run3.root',
    #        ROOT.kGray+1, ROOT.kBlack, 'BACKGROUND'),

    # Sample('ttbar', 'Zll_ttbar_run3.root',
    #        ROOT.kYellow, ROOT.kBlack, 'BACKGROUND'),
    
    # # Sample('ttbar_singlelep', 'Zll_ttbar_singlelep_run3.root',
    # #        ROOT.kYellow+2, ROOT.kBlack, 'BACKGROUND'),
    # # Sample('W + jets', 'Zll_VBS_run3.root,Zll_WZ_run3.root',
    # #    ROOT.kOrange+7, ROOT.kBlack, 'BACKGROUND'),

    # Sample('W + jets', 'Zll_Wjets_Sh_run3.root',
    #    ROOT.kOrange+7, ROOT.kBlack, 'BACKGROUND'),

    # Sample('single-top', 'Zll_stop_run3.root',
    #    ROOT.kCyan+2, ROOT.kBlack, 'BACKGROUND'),
    # # Data
    Sample('data', 'Zll_data_run3.root',
           ROOT.kBlack, ROOT.kBlack, 'DATA'),
    # Sample('MadGraph + Py8', 'Zll_Z_jets_MadGraph_run3.root',
    #        ROOT.kBlack, ROOT.kBlack, 'DATA'),
    
    

]


# Sample('W_jets', 'Zll_W_jets_run3.root',
#        ROOT.kOrange+7, ROOT.kBlack, 'BACKGROUND'),



# Sample('single_top', 'Zll_single_top_run3.root',
#        ROOT.kCyan+2, ROOT.kBlack, 'BACKGROUND'),


k = 1000.0
# Define the list of variables to plot
# variables = [
#   # L_ENHANCED KLF
#   Variable('L_ENHANCED_SV_MASS',"m_{SV} [MeV]", 'l-enhanced', 'NOSYS/Zll_basic_final/jet1_SV_mass_Zll_basic_final', 'VALIDATION',logPlot=True),  #perBinNorm=0.5*k)
#   #Variable('L_ENHANCED_GN2_J1','GN2 Score j1', 'l-enhanced', 'NOSYS/Zll_basic_final/jet1_GN2Score_Zll_basic_final', 'VALIDATION', rebin=8), 
#   Variable('L_ENHANCED_JET1_PT','Leading Jet p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/jet1_pt_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_EL1_PT','Leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/el1_pt_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_MU1_PT','Leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mu1_pt_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_EL2_PT','Sub-leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/el2_pt_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_MU2_PT','Sub-leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mu2_pt_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_MET_MET','MET [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/met_met_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_MLL','m_{ll} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mll_Zll_basic_final', 'VALIDATION'),
#   Variable('L_ENHANCED_PT_Z','p_{T}^{Z} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/pTZ_Zll_basic_final', 'VALIDATION'),
# ]
variables = [
  # L_ENHANCED KLF
Variable(
    'SV_MASS',
    "m_{SV} [MeV]",
    "#scale[0.01]{.}",
    'NOSYS/Zll_basic_final/jet1_SV_mass_Zll_basic_final',
    'VALIDATION',
    logPlot=True,
    rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],
    perBinNorm=1
),
   # Variable('SV_MASS',"m_{SV} [MeV]", "Label: "#scale[0.01]{.}",, 'NOSYS/Zll_basic_final/jet1_SV_mass_Zll_basic_final', 'VALIDATION',logPlot=True,rebinning=[-1000,0,0.5*k,1.0*k,1.5*k,2.0*k,2.5*k,3.0*k,4.0*k,5.0*k,6.0*k],perBinNorm=1),  #perBinNorm=0.5*k)
  #Variable('L_ENHANCED_GN2_J1','GN2 Score j1', 'l-enhanced', 'NOSYS/Zll_basic_final/jet1_GN2Score_Zll_basic_final', 'VALIDATION', rebin=8), 
  Variable('L_ENHANCED_JET1_PT','Leading Jet p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/jet1_pt_Zll_basic_final', 'VALIDATION',rebinning=[25,35,45,55,65,75,85,95,105,115,125,135,145,155,165,175,185,195,205,215,225,235,245,255,265,275,285,295,300],perBinNorm=1),#,cutValues=[2]),
  Variable('L_ENHANCED_MZJet1','Leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mZjet1_Zll_basic_final', 'VALIDATION'),#,cutValues=[2]),
Variable(
    'L_ENHANCED_GN2',
    'GN2 Score',
    'l-enhanced',
    'NOSYS/Zll_basic_final/jet1_GN2v01_score_Zll_basic_final',
    'VALIDATION',
    logPlot=True,
    rebinning=[-10,-9.5,-9,-8.5,-8,-7.5,-7,-6.5,-6,-5.5,-5,-4.5,-4,-3.75,-3.5,-3.25,-3,-2.75,-2.5,-2.25,-2,-1.5,-1,-0.5,0,0.5,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10],
               #-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,8,9,10], #rebinning=[-10, -7.5, -5.5, -4.75, -4.0, -3.25, -2.5, -1.75, -1.0,#           -0.25, 0.5, 1.25, 2.0, 3.5, 5.0, 6.5, 8.0, 9.5, 10.5],
    perBinNorm=1
),
Variable(
    'L_ENHANCED_GN2Flip_Score',
    'GN2Flip Score',
    'l-enhanced',
    'NOSYS/Zll_basic_final/jet1_GN2Flip_score_Zll_basic_final',
    'VALIDATION',
    logPlot=True,
    rebinning=[-10,-9.5,-9,-8.5,-8,-7.5,-7,-6.5,-6,-5.5,-5,-4.5,-4,-3.75,-3.5,-3.25,-3,-2.75,-2.5,-2.25,-2,-1.5,-1,-0.5,0,0.5,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10],
               #-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,8,9,10], #rebinning=[-10, -7.5, -5.5, -4.75, -4.0, -3.25, -2.5, -1.75, -1.0,#           -0.25, 0.5, 1.25, 2.0, 3.5, 5.0, 6.5, 8.0, 9.5, 10.5],
    perBinNorm=1
),

#,cutValues=[2]),
#   Variable('L_ENHANCED_EL1_PT','Leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/el1_pt_Zll_basic_final', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=1),#,cutValues=[2]),
#   Variable('L_ENHANCED_MU1_PT','Leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mu1_pt_Zll_basic_final', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=1),#,cutValues=[2]),
#   Variable('L_ENHANCED_EL2_PT','Sub-leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/el2_pt_Zll_basic_final', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=1),#,cutValues=[2]),
#   Variable('L_ENHANCED_MU2_PT','Sub-leading Lepton p_{T} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mu2_pt_Zll_basic_final', 'VALIDATION',rebinning=[25,30,40,50,60,75,100,125,150,200],perBinNorm=1),#,cutValues=[2]),
#   Variable('L_ENHANCED_MLL','m_{ll} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/mll_Zll_basic_final', 'VALIDATION',rebinning=[80,82,84,86,90,92,94,96,100,102],perBinNorm=1),#,cutValues=[2]),
  Variable('L_ENHANCED_PT_Z','p_{T}^{Z} [GeV]', 'l-enhanced', 'NOSYS/Zll_basic_final/pTZ_Zll_basic_final', 'VALIDATION',rebinning=[50,75,100,125,150,200,225,250,275,300], perBinNorm=1),#,cutValues=[2]),
]
CreateNormFactorsFor = {"Z + b-jet":{'NormFactor':'SFZ_jets','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}
#CreateNormFactorsFor = {"Sherpa":{'NormFactor':'SFZ_jets','Nominal':1.0,'Min':0,'Max':3,'Samples':[]}}

# CreateNormFactorsFor = {
#     "MCscale": {
#         "NormFactor": "MCscale",
#         "Nominal": 1.0,
#         "Min": 0.0,
#         "Max": 10.0,
#         "Samples": [
#             "ttbar_dilep_*",
#             "ttbar_singlelep_*",
#             "Z + light jet_*",
#             "Z + c-jet_*",
#             "Z + b-jet_*",
#             "W_jets_*",
#             "diboson_*",
#             "single_top_*"
#         ]
#     }
# }

if __name__=="__main__":
    print('This is a library of classes and functions. It cannot be run standalone.')