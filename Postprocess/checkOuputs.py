import os
import yaml 

def main():
    # Load configuration to extract the samples from there.
    config = {}
    pathToConfig = '../FastFramesConfig/sim_calib_config.yml'
    with open(pathToConfig, 'r') as stream:
        try:
            config = yaml.safe_load(stream)
        except yaml.YAMLError as exc:
            print(exc)
    samples = [i['name'] for i in config['samples']]

    # See what samples are available in the output directory
    outputDir = '../../results/'
    samplesInOutput = [i.replace('.root','') for i in os.listdir(outputDir)]

    for sample in samples:
        if sample not in samplesInOutput:
            print(f'{sample} is missing in the output directory.')

if __name__=='__main__':
    main()