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
numberOfThreads     = 16;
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
myGridOfFrequencies = FrequencyGrid(dates,highestPeriodFactor,highestFrequency);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();
trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% GLS : Fixed length - 1 frequency - Unit weight
fixedLengthType         = FourierSeriesType.FIXED_LENGTH;
gls1ComputerUnitWeight  = FourierSeriesPeridodogramLauncher(fixedLengthType, int32(1), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
unitWeightPeridogramGLS = gls1ComputerUnitWeight.computePeriodogram(observations);
unitWeightCdfGLS        = gls1ComputerUnitWeight.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% GLS : Fixed length - 1 frequency - fluxErrors
gls1ComputerFluxError   = FourierSeriesPeridodogramLauncher(fixedLengthType, int32(1), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS  = gls1ComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS         = gls1ComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(3)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, unitWeightPeridogramGLS, 'c','linewidth',2);
plot(trialPeriods, fluxErrorPeridogramGLS, 'b','linewidth',2);
plot(axisPeriod, unitWeightCdfGLS(indexThreshold) * ones(size(axisPeriod)), '--c','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS(indexThreshold) * ones(size(axisPeriod)), '--b','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS periodogram (unit weights)','GLS periodogram (flux error weights)',...
    '3\sigma probability (unit weights)','3\sigma probability (flux error weights)','True period')
title(ticName,'fontname','times','fontsize',20)

%% GLS : Fixed length - 10 frequencies - fluxErrors
gls10ComputerFluxError   = FourierSeriesPeridodogramLauncher(fixedLengthType, int32(10), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS10 = gls10ComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS10        = gls10ComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(4)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, fluxErrorPeridogramGLS, 'b','linewidth',2);
plot(trialPeriods, fluxErrorPeridogramGLS10, 'r','linewidth',2);
plot(axisPeriod, unitWeightCdfGLS(indexThreshold) * ones(size(axisPeriod)), '--b','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS10(indexThreshold) * ones(size(axisPeriod)), '--r','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS 1 frequency periodogram','GLS 10 frequencies periodogram',...
    'GLS 1 frequency 3\sigma probability','GLS 10 frequencies 3\sigma probability','True period')
title(ticName,'fontname','times','fontsize',20)

%% GLS : Higher length - 10 frequencies - fluxErrors
higherLengthType               = FourierSeriesType.HIGHER_LENGTH;
gls10HigherComputerFluxError   = FourierSeriesPeridodogramLauncher(higherLengthType, int32(10), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS10Higher = gls10HigherComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS10Higher        = gls10HigherComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% GLS : Lower length - 10 frequencies - fluxErrors
lowerLengthType                = FourierSeriesType.LOWER_LENGTH;
gls10LowerComputerFluxError    = FourierSeriesPeridodogramLauncher(lowerLengthType, int32(10), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS10Lower  = gls10LowerComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS10Lower         = gls10LowerComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(5)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, fluxErrorPeridogramGLS10, 'r','linewidth',2);
plot(trialPeriods, fluxErrorPeridogramGLS10Higher, 'g','linewidth',2);
plot(trialPeriods, fluxErrorPeridogramGLS10Lower, 'y','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS10(indexThreshold) * ones(size(axisPeriod)), '--r','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS10Higher(indexThreshold) * ones(size(axisPeriod)), '--g','linewidth',2);
plot(axisPeriod, fluxErrorCdfGLS10Lower(indexThreshold) * ones(size(axisPeriod)), '--y','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS 10 fixed frequencies periodogram','GLS Higher limit 10 frequencies periodogram','GLS Lower limit 10 frequencies periodogram',...
    'GLS 10 fixed frequencies 3\sigma probability','GLS Higher limit 10 frequencies 3\sigma probability','GLS Lower limit 10 frequencies 3\sigma probability','True period')
title(ticName,'fontname','times','fontsize',20)

%% Plot CDFs
figure(6)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(unitWeightCdfGLS, axisProba, 'c','linewidth',2)
plot(fluxErrorCdfGLS, axisProba, 'b','linewidth',2)
plot(fluxErrorCdfGLS10, axisProba, 'r','linewidth',2)
plot(fluxErrorCdfGLS10Higher, axisProba, 'g','linewidth',2)
plot(fluxErrorCdfGLS10Lower, axisProba, 'y','linewidth',2)
box('on')
set(gca,'xscale','linear','linewidth',2,'fontname','times','fontsize',20)
xlabel('F-Statistics','fontname','times','fontsize',20)
ylabel('Probability','fontname','times','fontsize',20)
legend('GLS 1 frequency periodogram (unit weights)','GLS 1 frequency periodogram (flux error weights)',...
    'GLS 10 frequencies periodogram (flux error weights)','Location','southeast')
title(ticName,'fontname','times','fontsize',20)

