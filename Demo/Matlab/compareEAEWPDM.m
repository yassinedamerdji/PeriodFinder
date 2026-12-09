%% Clear memory and clean all
clear;
close('all');
fclose('all');
clc;

%% Import Java code
javaclasspath(javaclasspath,'../jars/commons-rng-sampling-1.5.jar');
javaclasspath(javaclasspath,'../jars/commons-rng-simple-1.5.jar');
javaclasspath(javaclasspath,'../jars/commons-rng-client-api-1.5.jar');
javaclasspath(javaclasspath,'../jars/commons-rng-core-1.5.jar');
javaclasspath(javaclasspath,'../jars/commons-numbers-core-1.3.jar');
javaclasspath(javaclasspath,'../jars/commons-numbers-gamma-1.3.jar');
javaclasspath(javaclasspath,'../jars/PeriodFinderJava-1.0.jar');

import periodfinder.module.containers.*
import periodfinder.module.algos.*

%% Settings
highestPeriodFactor = 1.0;
highestFrequency    = 1;
numberOfThreads     = 16;
N_BINS              = 50;
randomSeed          = 0;
threshold           = erf(3 / sqrt(2));
% For this demo, we run with a small number. We recommend more than 10000
% realizations.
numberOfMonteCarloRealisations = 1000;
axisProba           = (1 : numberOfMonteCarloRealisations)' / numberOfMonteCarloRealisations;
indexThreshold      = round(threshold * numberOfMonteCarloRealisations);

%% Load real data
pathToData   = '/home/yassine/Desktop/RayaneTestStars/';

% Load EA
ticName        = 'TIC347820651';
allFits        = dir([pathToData,ticName,'/*.fits']);
datesEA        = [];
observationsEA = [];
errorBarsEA    = [];
truePeriodEA   = 2.84;

for iFits    = 1 : length(allFits)

    data         = fitsread([pathToData,ticName,'/',allFits(iFits).name],'binarytable');
    truePeriod   = 2.84;
    oneDates     = data{1};
    oneFlux      = data{8};
    oneFluxBars  = data{9};
    quality      = data{10};

    %% Clean data
    goodData     = (quality == 0) & isfinite(oneDates) & isfinite(oneFlux) & isfinite(oneFluxBars);
    oneDates     = oneDates(goodData);
    oneFlux      = oneFlux(goodData);
    oneFluxBars  = oneFluxBars(goodData);

    datesEA        = [datesEA; oneDates];
    observationsEA = [observationsEA; oneFlux];
    errorBarsEA    = [errorBarsEA;oneFluxBars];
end

% Load EW
ticName        = 'TIC098692626';
allFits        = dir([pathToData,ticName,'/*.fits']);
datesEW        = [];
observationsEW = [];
errorBarsEW    = [];
truePeriodEW   =  2.2924;

for iFits    = 1 : length(allFits)

    data         = fitsread([pathToData,ticName,'/',allFits(iFits).name],'binarytable');
    truePeriod   = 2.84;
    oneDates     = data{1};
    oneFlux      = data{8};
    oneFluxBars  = data{9};
    quality      = data{10};

    %% Clean data
    goodData     = (quality == 0) & isfinite(oneDates) & isfinite(oneFlux) & isfinite(oneFluxBars);
    oneDates     = oneDates(goodData);
    oneFlux      = oneFlux(goodData);
    oneFluxBars  = oneFluxBars(goodData);

    datesEW        = [datesEW; oneDates];
    observationsEW = [observationsEW; oneFlux];
    errorBarsEW    = [errorBarsEW;oneFluxBars];
end

%% The grid of trial frequencies EA
myGridOfFrequenciesEA = FrequencyGrid(datesEA,highestPeriodFactor,highestFrequency,100);
trialFrequenciesEA    = myGridOfFrequenciesEA.getTrialFrequencies();
trialPeriodsEA        = 1. ./ trialFrequenciesEA;
logMinPeriod          = log10(trialPeriodsEA(end));
logMaxPeriod          = log10(trialPeriodsEA(1));
axisPeriodEA          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% The grid of trial frequencies EW
myGridOfFrequenciesEW = FrequencyGrid(datesEW,highestPeriodFactor,highestFrequency,100);
trialFrequenciesEW    = myGridOfFrequenciesEW.getTrialFrequencies();
trialPeriodsEW        = 1. ./ trialFrequenciesEW;
logMinPeriod          = log10(trialPeriodsEW(end));
logMaxPeriod          = log10(trialPeriodsEW(1));
axisPeriodEW          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% AoV EA
aovComputerEA   = AnalyseOfVariancePeriodogramLauncher(myGridOfFrequenciesEA, int32(N_BINS), datesEA, int32(numberOfThreads));
peridogramAoVEA = aovComputerEA.computePeriodogram(observationsEA);
cdfAoVEA        = aovComputerEA.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% AoV EW
aovComputerEW   = AnalyseOfVariancePeriodogramLauncher(myGridOfFrequenciesEW, int32(N_BINS), datesEW, int32(numberOfThreads));
peridogramAoVEW = aovComputerEW.computePeriodogram(observationsEW);
cdfAoVEW        = aovComputerEW.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(1)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
subplot(1,2,1)
hold on
plot(trialPeriodsEA, peridogramAoVEA, 'k','linewidth',2);
plot(axisPeriodEA, cdfAoVEA(indexThreshold) * ones(size(axisPeriodEA)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriodEA * ones(size(axisPeriodEA)),(0 : theAxis(4) / 100 : theAxis(4))', ':m','linewidth',2);
box('on')
axis([trialPeriodsEA(end),trialPeriodsEA(1),0,theAxis(4)])
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('AoV F-statistics','fontname','times','fontsize',20)
title('EA')
legend([num2str(N_BINS),' bins'],['3\sigma probability (',num2str(N_BINS),' bins)'],'True period')
subplot(1,2,2)
hold on
plot(trialPeriodsEW, peridogramAoVEW, 'k','linewidth',2);
plot(axisPeriodEW, cdfAoVEW(indexThreshold) * ones(size(axisPeriodEW)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriodEW * ones(size(axisPeriodEW)),(0 : theAxis(4) / 100 : theAxis(4))', ':m','linewidth',2);
axis([trialPeriodsEW(end),trialPeriodsEW(1),0,theAxis(4)])
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('AoV F-statistics','fontname','times','fontsize',20)
title('EW')
legend([num2str(N_BINS),' bins'],['3\sigma probability (',num2str(N_BINS),' bins)'],'True period')
