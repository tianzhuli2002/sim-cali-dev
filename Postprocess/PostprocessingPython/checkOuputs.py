import os
from pathlib import Path
import yaml 

def main(resultsPath : str):
    # Load configuration to extract the samples from there.
    config = {}
    pathToConfig = Path(__file__).resolve().parents[2] / 'FastFramesConfig' / 'sim_calib_config.yml'
    with open(pathToConfig, 'r') as stream:
        try:
            config = yaml.safe_load(stream)
        except yaml.YAMLError as exc:
            print(exc)
    samples = [i['name'] for i in config['samples']]

    # See what samples are available in the output directory
    outputDir = resultsPath
    samplesInOutput = [i.replace('.root','') for i in os.listdir(outputDir)]

    allSamplesAvailable = True
    for sample in samples:
        if sample not in samplesInOutput:
            print(f'{sample} is missing in the output directory.')
            allSamplesAvailable = False
    
    # Inform the user if everything is there
    if allSamplesAvailable:
        print('All samples are available in the output directory.')
        return

if __name__=='__main__':
    main()
