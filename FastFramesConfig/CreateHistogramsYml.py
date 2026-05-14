import yaml

# Import the desired histograms
from Histogram import Histogram,createHistogramsForMultipleObjects  

jetHistogramsBase = [
Histogram(name='SV_mass',variable='jet_SVMass_NOSYS',minBin=0,maxBin=6000,nBins=24,histogramTitle='Secondary vertex mass all-jets',xAxisTitle='SV mass',yAxisTitle='Events',units='MeV'),
Histogram(name='pt',variable='jet_pt_NOSYS',minBin=0,maxBin=300,nBins=60,histogramTitle='Transverse momentum all-jets',xAxisTitle='p_{T}',yAxisTitle='Events',units='GeV'),
Histogram(name='eta',variable='jet_eta_NOSYS',minBin=-3,maxBin=3,nBins=60,histogramTitle='Pseudorapidity all-jets',xAxisTitle='#eta',yAxisTitle='Events',units=''),
Histogram(name='phi',variable='jet_phi_NOSYS',minBin=-3.2,maxBin=3.2,nBins=64,histogramTitle='Azimuthal angle all-jets',xAxisTitle='#phi',yAxisTitle='Events',units=''),
Histogram(name='GN2Score',variable='jet_GN2v01_b_discriminant_NOSYS',minBin=-15,maxBin=15,nBins=150,histogramTitle='GN2v01 b-tag score all-jets',xAxisTitle='GN2Score',yAxisTitle='Events',units=''),
]

# Create jet histograms for multiple objects
jetHistograms = []
for baseHisto in jetHistogramsBase:
    jetHistograms += createHistogramsForMultipleObjects(baseHisto,'jet',4)


# Open a file in write mode
with open('ElectronHistograms.yml', 'w') as file:
    for histogram in jetHistograms:
        yaml.dump([histogram.toDict()], file, sort_keys=False)
