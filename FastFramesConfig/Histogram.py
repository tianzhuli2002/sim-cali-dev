############################################################################################################
# Storage class for histogram information
class Histogram:
    def __init__(self, name, variable, minBin=0, maxBin=0, nBins=0, nBinEdges=[], histogramTitle='' , xAxisTitle='',yAxisTitle='', units=''):
        self.m_name = name
        self.m_variable = variable
        self.m_minBin = minBin
        self.m_maxBin = maxBin
        self.m_nBins = nBins
        if nBinEdges != []:
            if (minBin+maxBin+nBins) == 0:
                self.m_binEdges = nBinEdges
            else :
                raise ValueError('Please provide either constant binning via (minBin,maxBin,nBin) or nBinEdges, not both.')
        else:
            if (minBin+maxBin+nBins) == 0:
                raise ValueError('Please provide either constant binning via (minBin,maxBin,nBin) or nBinEdges.')
        self.m_binEdges = nBinEdges
        self.m_histogramTitle = histogramTitle
        self.m_xAxisTitle = xAxisTitle
        self.m_yAxisTitle = yAxisTitle
        self.m_units = units
        

    def __str__(self):
        return 'Name: {}\nVariable: {}\nMinBin: {}\nMaxBin: {}\nNBins: {}\nBinEdges: {}\nHistogramTitle: {}\nXAxisTitle: {}\nYAxisTitle: {}\nUnits: {}\n'.format(self.m_name, self.m_variable, self.m_minBin, self.m_maxBin, self.m_nBins, self.m_binEdges, self.m_histogramTitle, self.m_xAxisTitle, self.m_yAxisTitle, self.m_units)

    def toDict(self):
        objectDict = {}
        objectDict['name'] = self.m_name
        units = self.m_units
        if units != '':
            units = '['+units+']'
        objectDict['title'] = "{};{};{}".format(self.m_histogramTitle,self.m_xAxisTitle+' '+units,self.m_yAxisTitle)
        objectDict['definition'] = self.m_variable

        # Define the binning entry
        objectDict['binning'] = {}
        if self.m_binEdges == []:
            objectDict['binning']['min'] = self.m_minBin
            objectDict['binning']['max'] = self.m_maxBin
            objectDict['binning']['number_of_bins'] = self.m_nBins
        else:
            objectDict['binning']['bin_edges'] = self.m_binEdges

        return objectDict


def addTagInPosition(index,tag,string,separator,joiner='_',replace=True):

    string = string.split(separator)
    length = len(string)
    if replace:
        string.pop(index)
    if index<0:
        index = length + index + 1
        string.insert(index,tag)
    else:
        string.insert(index,tag)
    newString = joiner.join(string)
    return newString


def createHistogramsForMultipleObjects(modelHistogramHistogram,objectTag,nObjects,createInclusiveHistogram=True):
    histograms = []
    if createInclusiveHistogram:
        newName = addTagInPosition(0,'jet',modelHistogramHistogram.m_name,'_',joiner='_',replace=False)
        newVariable = addTagInPosition(0,objectTag,modelHistogramHistogram.m_variable,'_')
        newHistogramTitle = addTagInPosition(-1,'all-jets',modelHistogramHistogram.m_histogramTitle,' ',joiner=' ')
        newXAxisTitle = addTagInPosition(-1,'jets',modelHistogramHistogram.m_xAxisTitle,' ',joiner=' ',replace=False)

        # Use same parameters from modelHistogramHistogram
        newHistogram = Histogram(name=newName,variable=newVariable,minBin=modelHistogramHistogram.m_minBin,maxBin=modelHistogramHistogram.m_maxBin,nBins=modelHistogramHistogram.m_nBins,nBinEdges=modelHistogramHistogram.m_binEdges,histogramTitle=newHistogramTitle,xAxisTitle=newXAxisTitle,yAxisTitle=modelHistogramHistogram.m_yAxisTitle,units=modelHistogramHistogram.m_units)
        histograms = [newHistogram]
    for i in range(nObjects):
        tag = objectTag+str(i+1)
        newName = addTagInPosition(0,tag,modelHistogramHistogram.m_name,'_',joiner='_',replace=False)
        newVariable = addTagInPosition(0,tag,modelHistogramHistogram.m_variable,'_')
        newHistogramTitle = addTagInPosition(-1,tag,modelHistogramHistogram.m_histogramTitle,' ',joiner=' ')
        newXAxisTitle = addTagInPosition(-1,tag,modelHistogramHistogram.m_xAxisTitle,' ',joiner=' ',replace=False)

        # Use same parameters from modelHistogramHistogram
        newHistogram = Histogram(name=newName,variable=newVariable,minBin=modelHistogramHistogram.m_minBin,maxBin=modelHistogramHistogram.m_maxBin,nBins=modelHistogramHistogram.m_nBins,nBinEdges=modelHistogramHistogram.m_binEdges,histogramTitle=newHistogramTitle,xAxisTitle=newXAxisTitle,yAxisTitle=modelHistogramHistogram.m_yAxisTitle,units=modelHistogramHistogram.m_units)
        histograms.append(newHistogram)
    return histograms

def splitHistogramsByVariable(modelHistogram,variable,ranges,createInclusiveHistogram=True):
    return 0






