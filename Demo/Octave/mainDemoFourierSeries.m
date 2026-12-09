%% Clear memory and clean all
clear;
close('all');
fclose('all');
clc;

% Load cfitsio package
pkg load cfitsio

%% Import Java code
javaaddpath(javaclasspath,'../jars/commons-rng-sampling-1.5.jar');
javaaddpath(javaclasspath,'../jars/commons-rng-simple-1.5.jar');
javaaddpath(javaclasspath,'../jars/commons-rng-client-api-1.5.jar');
javaaddpath(javaclasspath,'../jars/commons-rng-core-1.5.jar');
javaaddpath(javaclasspath,'../jars/commons-numbers-core-1.3.jar');
javaaddpath(javaclasspath,'../jars/commons-numbers-fraction-1.3.jar');
javaaddpath(javaclasspath,'../jars/commons-numbers-gamma-1.3.jar');
javaaddpath(javaclasspath,'../jars/PeriodFinderJava-1.0.jar');

%% Settings
highestPeriodFactor = 1.0;
highestFrequency    = 1;
resetEveryCos       = 10000;
numberOfThreads     = 4;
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
myFigure = figure(1);
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
errorbar(dates,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('TIME (BJD - 2457000, days)','fontname','times','fontsize',20)
ylabel('PDCSAP\_FLUX (e^- / s)','fontname','times','fontsize',20)
title(ticName,'fontname','times','fontsize',20)

phases = dates / truePeriod;
phases = phases - floor(phases);

myFigure = figure(2);
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
errorbar(phases,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('PHASE','fontname','times','fontsize',20)
ylabel('PDCSAP\_FLUX (e^- / s)','fontname','times','fontsize',20)
title(ticName,'fontname','times','fontsize',20)
theAxis = axis;
axis([0,1,theAxis(3),theAxis(4)])

%% The grid of trial frequencies
myGridOfFrequencies = javaObject ("periodfinder.module.containers.FrequencyGrid",dates,highestPeriodFactor,highestFrequency);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();
trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% GLS : Fixed length - 1 frequency - Unit weight
typeOfFourier           = java_get("periodfinder.module.algos.FourierSeriesType","FIXED_LENGTH");
gls1ComputerUnitWeight  = javaObject ("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",typeOfFourier, int32(1), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
unitWeightPeridogramGLS = gls1ComputerUnitWeight.computePeriodogram(observations);
unitWeightCdfGLS        = gls1ComputerUnitWeight.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% GLS : Fixed length - 1 frequency - fluxErrors
gls1ComputerFluxError   = javaObject ("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",typeOfFourier, int32(1), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS  = gls1ComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS         = gls1ComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

myFigure = figure(3);
clf
set(gcf,'units','normalized','position',[0,0,1,1])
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
gls10ComputerFluxError   = javaObject ("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",typeOfFourier, int32(10), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
fluxErrorPeridogramGLS10 = gls10ComputerFluxError.computePeriodogram(observations);
fluxErrorCdfGLS10        = gls10ComputerFluxError.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

myFigure = figure(4);
clf
set(gcf,'units','normalized','position',[0,0,1,1])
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

%% Plot CDFs
myFigure = figure(5);
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
plot(unitWeightCdfGLS, axisProba, 'c','linewidth',2)
plot(fluxErrorCdfGLS, axisProba, 'b','linewidth',2)
plot(fluxErrorCdfGLS10, axisProba, 'r','linewidth',2)
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('F-Statistics','fontname','times','fontsize',20)
ylabel('Probability','fontname','times','fontsize',20)
legend('GLS 1 frequency periodogram (unit weights)','GLS 1 frequency periodogram (flux error weights)',...
    'GLS 10 frequencies periodogram (flux error weights)','Location','southeast')
title(ticName,'fontname','times','fontsize',20)

