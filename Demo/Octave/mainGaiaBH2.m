%%This is a comparison between the available peridodograms applied to a detached eclipsing binary

%% Clear memory and clean all
clear;
close('all');
fclose('all');
clc;

%% Import Java code
javaaddpath(javaclasspath,'../../jars/commons-rng-sampling-1.5.jar');
javaaddpath(javaclasspath,'../../jars/commons-rng-simple-1.5.jar');
javaaddpath(javaclasspath,'../../jars/commons-rng-client-api-1.5.jar');
javaaddpath(javaclasspath,'../../jars/commons-rng-core-1.5.jar');
javaaddpath(javaclasspath,'../../jars/commons-numbers-core-1.3.jar');
javaaddpath(javaclasspath,'../../jars/commons-numbers-fraction-1.3.jar');
javaaddpath(javaclasspath,'../../jars/commons-numbers-gamma-1.3.jar');
javaaddpath(javaclasspath,'../../jars/PeriodFinderJava-1.0.jar');

%% Global settings for the periodograms
% The lowest trial frequency = 1 / (highestPeriodFactor * time baseline)
highestPeriodFactor = 1.5;
% The highest trial frequency
highestFrequency    = 4.0;
% The step of frequency = 1 / (stepFrequencyFactor * T)
stepFrequencyFactor = 100.;
% Update cos(Phase) and sin(Phase) using trigonometric expressions for every resetEveryCos frequencies
resetEveryCos       = 10000;
% The number of threads
numberOfThreads     = 4;
% The random seed
randomSeed          = 0;
% The number of noise realisations to compute Empirical Cumulative Distriution Functions (ECDF)
% For a fast demo, we put 100 only.
numberOfMonteCarloRealisations = 100;
% The probability threshold when the peridogram maximizes
threshold           = 0.95;
% The index of the probability threshold in white noise ECDF functions
indexThreshold1     = floor(threshold * numberOfMonteCarloRealisations) + 1; % +1 for matlab

%% Load data corresponding to TESS light curve of a detached eclipsing binary star
pathToData   = '../data/';
targetName   = 'GaiaBH2';
data         = load([pathToData, targetName, '.txt']);
targetName   = 'Gaia BH2';
truePeriod   = 1276;
dates        = data(:,2);
observations = data(:,3);
errorBars    = data(:,4);

%% Clean data : the Java package does not clean the data. Data cleaning must be done before.
goodData     = isfinite(dates) & isfinite(observations) & isfinite(errorBars);
dates        = dates(goodData);
observations = observations(goodData);
errorBars    = errorBars(goodData);

if length(dates) < 5
    error('No enough data to do period search');
end

% The index of the probability threshold in shuffle ECDF functions
indexThreshold2  = floor(threshold * (length(dates) - 1)) + 1;

%% Plot the light curve as function of time
figure(1)
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
errorbar(dates,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('Time [BJD - J2017.5]','fontname','times','fontsize',20)
ylabel('Radial velocity [km/s]','fontname','times','fontsize',20)
title(targetName,'fontname','times','fontsize',20)

%% Plot the phase folded light curve using the true period
phases = dates / truePeriod;
phases = phases - floor(phases);

figure(2)
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
errorbar(phases,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('Phase','fontname','times','fontsize',20)
ylabel('Radial velocity [km/s]','fontname','times','fontsize',20)
title(targetName,'fontname','times','fontsize',20)

%% Define the grid of trial frequencies for the peridograms
myGridOfFrequencies = javaObject("periodfinder.module.containers.FrequencyGrid",dates,highestPeriodFactor,highestFrequency,stepFrequencyFactor);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();
trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% Compule Fourier peridogram (pure sine)
fixedLengthType     = java_get("periodfinder.module.algos.FourierSeriesType","FIXED_LENGTH");
gls1Computer        = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher", fixedLengthType, int32(1), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS1      = gls1Computer.computePeriodogram(observations);
cdfGLS11            = gls1Computer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS12            = gls1Computer.computeShuffleECDF(observations);

peakExtractorGLS    = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS1,true);
% Peaks from the threshold of the white noise CDF
peaksGLS11          = peakExtractorGLS.getIndicesOfSignificantExtrema(cdfGLS11(indexThreshold1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS12          = peakExtractorGLS.getIndicesOfSignificantExtrema(cdfGLS12(indexThreshold2)) + 1;

figure(3)
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS1, 'k','linewidth',2);
plot(axisPeriod, cdfGLS11(indexThreshold1) * ones(size(axisPeriod)),'--k')
plot(axisPeriod, cdfGLS12(indexThreshold2) * ones(size(axisPeriod)),'-.k')
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
plot(trialPeriods(peaksGLS11), peridogramGLS1(peaksGLS11), 'or','linewidth',2);
plot(trialPeriods(peaksGLS12), peridogramGLS1(peaksGLS12), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS periodogram','95% probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF', ...
'Location','northwest');
title(targetName,'fontname','times','fontsize',20)

%% Compule Fourier peridogram (pure sine + 1 harmonic)
gls2Computer         = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher", fixedLengthType, int32(2), ...
    myGridOfFrequencies, dates, errorBars, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS2       = gls2Computer.computePeriodogram(observations);
cdfGLS21             = gls2Computer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS22             = gls2Computer.computeShuffleECDF(observations);

peakExtractorGLS2    = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS2,true);
% Peaks from the threshold of the white noise CDF
peaksGLS21           = peakExtractorGLS2.getIndicesOfSignificantExtrema(cdfGLS21(indexThreshold1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS22           = peakExtractorGLS2.getIndicesOfSignificantExtrema(cdfGLS22(indexThreshold2)) + 1;

figure(4)
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS2, 'k','linewidth',2);
plot(axisPeriod, cdfGLS21(indexThreshold1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, cdfGLS22(indexThreshold2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
plot(trialPeriods(peaksGLS21), peridogramGLS2(peaksGLS21), 'or','linewidth',2);
plot(trialPeriods(peaksGLS22), peridogramGLS2(peaksGLS22), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS 2 sines periodogram','95% probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF', ...
'Location','northwest');
title(targetName,'fontname','times','fontsize',20)

%% Compule the Semi Keplerian peridogram
glsKeplerComputer    = javaObject("periodfinder.module.algos.SemiKeplerianPeriodogramLauncher", myGridOfFrequencies, dates, errorBars, ...
    int32(resetEveryCos), int32(numberOfThreads));
peridogramKepler     = glsKeplerComputer.computePeriodogram(observations);
cdfKepler1           = glsKeplerComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfKepler2           = glsKeplerComputer.computeShuffleECDF(observations);

peakExtractorKepler  = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramKepler,true);
% Peaks from the threshold of the white noise CDF
peaksKepler1         = peakExtractorKepler.getIndicesOfSignificantExtrema(cdfKepler1(indexThreshold1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksKepler2         = peakExtractorKepler.getIndicesOfSignificantExtrema(cdfKepler2(indexThreshold2)) + 1;

figure(5)
clf
set(gcf,'units','normalized','position',[0,0,1,1])
hold on
plot(trialPeriods, peridogramKepler, 'k','linewidth',2);
plot(axisPeriod, cdfKepler1(indexThreshold1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, cdfKepler2(indexThreshold2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
plot(trialPeriods(peaksKepler1), peridogramKepler(peaksKepler1), 'or','linewidth',2);
plot(trialPeriods(peaksKepler2), peridogramKepler(peaksKepler2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS 2 sines periodogram','95% probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF', ...
'Location','northwest');
title(targetName,'fontname','times','fontsize',20)
