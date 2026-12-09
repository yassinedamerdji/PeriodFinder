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
randomSeed          = 0;
threshold           = erf(3 / sqrt(2));
polyDegree          = 2;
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

    oneFlux      = normaliseContinuum(oneDates,oneFlux,[], polyDegree);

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

    oneFlux      = normaliseContinuum(oneDates,oneFlux,[], polyDegree);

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

%% Stetson EA
stetsonComputerEA   = StetsonPeriodogramLauncher(myGridOfFrequenciesEA, datesEA, int32(numberOfThreads));
peridogramStesonEA  = stetsonComputerEA.computePeriodogram(observationsEA);
%cdfStetsonEA        = stetsonComputerEA.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% AoV EW
stetsonComputerEW   = StetsonPeriodogramLauncher(myGridOfFrequenciesEW, datesEW, int32(numberOfThreads));
peridogramStesonEW  = stetsonComputerEW.computePeriodogram(observationsEW);
%cdfStetsonEW        = stetsonComputerEW.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(1)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
subplot(1,2,1)
hold on
plot(trialPeriodsEA, peridogramStesonEA, 'b','linewidth',2);
%plot(axisPeriodEA, cdfStetsonEA(indexThreshold) * ones(size(axisPeriodEA)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriodEA * ones(size(axisPeriodEA)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
axis([trialPeriodsEA(end),trialPeriodsEA(1),0,theAxis(4)])
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('AoV F-statistics','fontname','times','fontsize',20)
title('EA')
legend('Stetson statistics','3\sigma probability','True period')
subplot(1,2,2)
hold on
plot(trialPeriodsEW, peridogramStesonEW, 'b','linewidth',2);
%plot(axisPeriodEW, cdfStetsonEW(indexThreshold) * ones(size(axisPeriodEW)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriodEW * ones(size(axisPeriodEW)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
axis([trialPeriodsEW(end),trialPeriodsEW(1),0,theAxis(4)])
box('on')
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('AoV F-statistics','fontname','times','fontsize',20)
title('EW')
legend('Stetson statistics','3\sigma probability','True period')