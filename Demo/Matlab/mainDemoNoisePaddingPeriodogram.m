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
javaclasspath(javaclasspath,'../jars/commons-numbers-fraction-1.3.jar');
javaclasspath(javaclasspath,'../jars/commons-numbers-gamma-1.3.jar');
javaclasspath(javaclasspath,'../jars/PeriodFinderJava-1.0.jar');

import periodfinder.module.containers.*
import periodfinder.module.algos.*

%% Settings
highestPeriodFactor = 1.0;
highestFrequency    = 1;
resetEveryCos       = 10000;
numberOfThreads     = 12;
randomSeed          = 0;
threshold           = erf(3 / sqrt(2));
% For this demo, we run with a small number. We recommend more than 10000
% realizations.
numberOfMonteCarloRealisations = 1000;
axisProba           = (1 : numberOfMonteCarloRealisations)' / numberOfMonteCarloRealisations;
indexThreshold      = round(threshold * numberOfMonteCarloRealisations);

%% Load real data
pathToData   = '../data/';
ticName      = 'TIC068156849';
data         = fitsread([pathToData,'hlsp_tess-spoc_tess_phot_0000000068156849-s0018_tess_v1_lc.fits'],'binarytable');
truePeriod   = 5.0536;
dates        = data{1};
observations = data{8};
errorBars    = data{9};
quality      = data{10};

%% Clean data
goodData     = (quality == 0) & isfinite(dates) & isfinite(observations) & isfinite(errorBars);
dates        = dates(goodData);
observations = observations(goodData);
errorBars    = errorBars(goodData);

%% Plot the data
figure(1)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
errorbar(dates,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('TIME (BJD - 2457000, days)','fontname','times','fontsize',20)
ylabel('PDCSAP\_FLUX (e^- / s)','fontname','times','fontsize',20)
title(ticName,'fontname','times','fontsize',20)

phases = dates / truePeriod;
phases = phases - floor(phases);

figure(2)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
errorbar(phases,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('PHASE','fontname','times','fontsize',20)
ylabel('PDCSAP\_FLUX (e^- / s)','fontname','times','fontsize',20)
title(ticName,'fontname','times','fontsize',20)

%% The grid of trial frequencies
myGridOfFrequencies = FrequencyGrid(dates,highestFrequency);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();

trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% GLS : Fixed length - 1 frequency - fluxErrors
fixedLengthType         = FourierSeriesType.FIXED_LENGTH;
gls1ComputerFluxError   = FourierSeriesPeridodogramLauncher(fixedLengthType, int32(1), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS  = gls1ComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS         = gls1ComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% GLS : Fixed length - 1 frequency - fluxErrors
noisePaddingComputer    = NoisePaddingPeridodogramLauncher(myGridOfFrequencies, dates, errorBars, ...
                          int32(numberOfThreads), int64(randomSeed));
noisePaddingPeridogram  = noisePaddingComputer.computePeriodogram(observations);
noisePaddingCdf         = noisePaddingComputer.computeCDF(int32(numberOfMonteCarloRealisations));

figure(3)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, fluxErrorPeridogramGLS, 'c','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS(indexThreshold) * ones(size(axisPeriod)), '--c','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS periodogram','3\sigma probability','True period')
title(ticName,'fontname','times','fontsize',20)

figure(4)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, noisePaddingPeridogram, 'b','linewidth',2);
plot(axisPeriod, noisePaddingCdf(indexThreshold) * ones(size(axisPeriod)), '--b','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('Power','fontname','times','fontsize',20)
legend('Noise padding periodogram', '3\sigma probability','True period')
title(ticName,'fontname','times','fontsize',20)

