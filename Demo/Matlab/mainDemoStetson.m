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
numberOfThreads     = 4;
randomSeed          = 0;
threshold           = 1. - erf(3 / sqrt(2));
% For this demo, we run with a small number. We recommend more than 10000
% realizations.
numberOfMonteCarloRealisations = 1000;
axisProba           = 1. - (1 : numberOfMonteCarloRealisations)' / numberOfMonteCarloRealisations;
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
myGridOfFrequencies = FrequencyGrid(dates,highestPeriodFactor,highestFrequency);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();
trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% Stetson - Unit weighting
stetsonComputerUnitWeight   = StetsonPeriodogramLauncher(myGridOfFrequencies, dates, int32(numberOfThreads));
unitWeightPeridogramStetson = stetsonComputerUnitWeight.computePeriodogram(observations);
unitWeightCdfStetson        = stetsonComputerUnitWeight.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% Stetson - fluxErrors weighting
stetsonComputerFluxError   = StetsonPeriodogramLauncher(myGridOfFrequencies, dates, errorBars, int32(numberOfThreads));
fluxErrorPeridogramStetson = stetsonComputerFluxError.computePeriodogram(observations);
fluxErrorCdfStetson        = stetsonComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(3)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, unitWeightPeridogramStetson, 'c','linewidth',2);
plot(trialPeriods, fluxErrorPeridogramStetson, 'b','linewidth',2);
plot(axisPeriod, unitWeightCdfStetson(indexThreshold) * ones(size(axisPeriod)), '--c','linewidth',2);
plot(axisPeriod, fluxErrorCdfStetson(indexThreshold) * ones(size(axisPeriod)), '--b','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('Stetson statistics','fontname','times','fontsize',20)
legend('Stetson periodogram (unit weights)','Stetson periodogram (flux error weights)',...
    '3\sigma probability (unit weights)','3\sigma probability (flux error weights)','True period')
title(ticName,'fontname','times','fontsize',20)

%% Plot CDFs
figure(4)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(unitWeightCdfStetson, axisProba, 'c','linewidth',2)
plot(fluxErrorCdfStetson, axisProba, 'b','linewidth',2)
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('F-Statistics','fontname','times','fontsize',20)
ylabel('Probability','fontname','times','fontsize',20)
legend('Stetson periodogram (unit weights)','Stetson periodogram (flux error weights)',...
    'Location','northeast')
title(ticName,'fontname','times','fontsize',20)

