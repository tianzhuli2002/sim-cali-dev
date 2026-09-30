#!/usr/bin/env python3
"""Export the exact TREx input histograms of regions directly sensitive to
SFc_pcbt65_140_400. Read-only; uses the existing HistFactory channel XMLs.
Run on the machine with the fit's actual Histograms/ and PyROOT installed.
"""
import argparse
import csv
from pathlib import Path
import xml.etree.ElementTree as ET


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--roostats', required=True, type=Path, help='Fit output RooStats directory')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    import ROOT
    ROOT.gROOT.SetBatch(True)
    target = 'SFc_pcbt65_140_400'
    squared = 'SquaredSFc_pcbt65_140_400'
    files = sorted(args.roostats.glob('*.xml'))
    regions = []
    for xml_path in files:
        tree = ET.parse(xml_path)
        channel = tree.getroot()
        if channel.tag != 'Channel':
            continue
        samples = channel.findall('Sample')
        if not any(
            any(f.attrib.get('Name') in (target, squared) for f in sample.findall('NormFactor'))
            for sample in samples
        ):
            continue
        regions.append((channel, xml_path.name))
    if not regions:
        raise SystemExit('No regions with direct SFc65_140_400 attachments found')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    opened = {}
    count = 0
    sample_count = 0
    columns = ['region','channel','sample','is_data','direct_target','factors',
               'bin','bin_low','bin_high','sumw','sumw2','input_file','object_path','channel_xml']
    try:
        with args.output.open('w', newline='') as out:
            writer = csv.DictWriter(out, fieldnames=columns)
            writer.writeheader()
            for channel, xml_name in regions:
                region = channel.attrib['Name']
                kind = ('zll' if region.startswith('Zll_') else
                        'electron_blep' if region.startswith('B_ENHANCED_') else
                        'muon_wprobe' if region.startswith('CL_ENHANCED_') else 'other')
                data = channel.find('Data')
                if data is None:
                    raise RuntimeError(f'{region}: missing Data element')
                entries = [('DATA',data,True)] + [
                    (s.attrib.get('Name',''),s,False) for s in channel.findall('Sample')
                ]
                for sample_name,entry,is_data in entries:
                    factors = [n.attrib['Name'] for n in entry.findall('NormFactor')]
                    source = Path(entry.attrib.get('InputFile',''))
                    if not source.is_file():
                        raise FileNotFoundError(f'{region}/{sample_name}: {source}')
                    filename = str(source)
                    if filename not in opened:
                        handle = ROOT.TFile.Open(filename, 'READ')
                        if not handle or handle.IsZombie():
                            raise RuntimeError(f'Cannot open ROOT file: {filename}')
                        opened[filename] = handle
                    obj_path = entry.attrib.get('HistoPath','').strip('/') + '/' + entry.attrib['HistoName']
                    hist = opened[filename].Get(obj_path)
                    if not hist or not hist.InheritsFrom('TH1'):
                        raise RuntimeError(f'{region}/{sample_name}: missing TH1 {obj_path}')
                    if hist.GetDimension() != 1:
                        raise RuntimeError(f'Expected 1D fit observable: {obj_path}')
                    sample_count += 1
                    for bin_id in range(1, hist.GetNbinsX()+1):
                        low = hist.GetXaxis().GetBinLowEdge(bin_id)
                        high = hist.GetXaxis().GetBinUpEdge(bin_id)
                        writer.writerow(dict(
                            region=region,channel=kind,sample=sample_name,is_data=int(is_data),
                            direct_target=int(target in factors or squared in factors),
                            factors=';'.join(factors),bin=bin_id,bin_low=repr(low),bin_high=repr(high),
                            sumw=repr(hist.GetBinContent(bin_id)),sumw2=repr(hist.GetBinError(bin_id)**2),
                            input_file=source.name,object_path=obj_path,channel_xml=xml_name,
                        ))
                        count += 1
    finally:
        for handle in opened.values(): handle.Close()
    print(f'Exported {len(regions)} regions, {sample_count} data/MC histograms, {count} final bins')
    print(f'Output: {args.output} ({args.output.stat().st_size:,} bytes)')
    print('These are the exact input fit bins, NOT post-fit predictions or profiled likelihood contributions.')

if __name__ == '__main__':
    main()
