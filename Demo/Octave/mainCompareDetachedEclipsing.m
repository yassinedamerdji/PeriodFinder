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
thresholdMax1       = erf(3 / sqrt(2));
% The index of the probability threshold in white noise ECDF functions
indexThresholdMax1  = floor(thresholdMax1 * numberOfMonteCarloRealisations) + 1; % +1 for matlab
% The probability threshold when the peridogram maximizes
thresholdMax2       = 0.95;
% The probability threshold when the peridogram minimizes
thresholdMin1       = 1. - thresholdMax1;
% The index of the probability threshold in ECDF functions
indexThresholdMin1  = floor(thresholdMin1 * numberOfMonteCarloRealisations) + 1; % +1 for matlab
% The probability threshold when the peridogram maximizes
thresholdMin2       = 0.05;
% The number of phase bins in AoV and Entropy peridograms
numberOfPhaseBins   = 10;
% The number of flux bins in the Entropy peridograms
numberOfFluxBins    = 20;

%% Load data corresponding to TESS light curve of a detached eclipsing binary star
pathToData     = '../data/';
targetName     = 'ZZ_UMa';
data           = load([pathToData, targetName, '.txt']);
targetName     = 'ZZ UMa';
truePeriod     = 2.299146;
halfTruePeriod = truePeriod / 2.;
dates          = data(:,1);
observations   = data(:,2);
errorBars      = data(:,3);

%% Clean data : the Java package does not clean the data. Data cleaning must be done before.
goodData     = isfinite(dates) & isfinite(observations) & isfinite(errorBars);
dates        = dates(goodData);
observations = observations(goodData);
errorBars    = errorBars(goodData);

if length(dates) < 5
    error('No enough data to do period search');
end

% The index of the probability threshold in shuffle ECDF functions
indexThresholdMax2  = floor(thresholdMax2 * (length(dates) - 1));
indexThresholdMin2  = floor(thresholdMin2 * (length(dates) - 1));

%% Plot the light curve as function of time
figure(1)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
errorbar(dates,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('Time [BJD - 2457000]','fontname','times','fontsize',20)
ylabel('Flux [e^-/s]','fontname','times','fontsize',20)
title(targetName,'fontname','times','fontsize',20)

%% Plot the phase folded light curve using the true period
phases = dates / truePeriod;
phases = phases - floor(phases);

figure(2)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
errorbar(phases,observations,errorBars,'.k')
box('on')
set(gca,'linewidth',2,'fontname','times','fontsize',20)
xlabel('Phase','fontname','times','fontsize',20)
ylabel('Flux [e^-/s]','fontname','times','fontsize',20)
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
gls1Computer        = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",fixedLengthType, int32(1), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS1      = gls1Computer.computePeriodogram(observations);
cdfGLS11            = gls1Computer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS12            = gls1Computer.computeShuffleECDF(observations);

peakExtractorGLS    = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS1,true);
% Peaks from the threshold of the white noise CDF
peaksGLS11          = peakExtractorGLS.getIndicesOfSignificantExtrema(cdfGLS11(indexThresholdMax1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS12          = peakExtractorGLS.getIndicesOfSignificantExtrema(cdfGLS12(indexThresholdMax2)) + 1;

figure(3)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS1, 'k','linewidth',2);
plot(axisPeriod, cdfGLS11(indexThresholdMax1) * ones(size(axisPeriod)),'--k')
plot(axisPeriod, cdfGLS12(indexThresholdMax2) * ones(size(axisPeriod)),'-.k')
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksGLS11), peridogramGLS1(peaksGLS11), 'or','linewidth',2);
plot(trialPeriods(peaksGLS12), peridogramGLS1(peaksGLS12), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compule Fourier peridogram (pure sine + 9 harmonics)
gls10Computer        = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",fixedLengthType, int32(10), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS10      = gls10Computer.computePeriodogram(observations);
cdfGLS101            = gls10Computer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS102            = gls10Computer.computeShuffleECDF(observations);

peakExtractorGLS10   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS10,true);
% Peaks from the threshold of the white noise CDF
peaksGLS101          = peakExtractorGLS10.getIndicesOfSignificantExtrema(cdfGLS101(indexThresholdMax1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS102          = peakExtractorGLS10.getIndicesOfSignificantExtrema(cdfGLS102(indexThresholdMax2)) + 1;

figure(4)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS10, 'k','linewidth',2);
plot(axisPeriod, cdfGLS101(indexThresholdMax1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, cdfGLS102(indexThresholdMax2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksGLS101), peridogramGLS10(peaksGLS101), 'or','linewidth',2);
plot(trialPeriods(peaksGLS102), peridogramGLS10(peaksGLS102), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('F-Statistics','fontname','times','fontsize',20)
legend('GLS 10 sines periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compule Fourier peridogram pure sine + 9 harmonics. Stop at the maximum significant expansion length
typeOfFourier           = java_get("periodfinder.module.algos.FourierSeriesType","HIGHER_LENGTH");
gls10MaxComputer        = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",typeOfFourier, int32(10), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS10Max      = gls10MaxComputer.computePeriodogram(observations);
cdfGLS101Max            = gls10MaxComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS102Max            = gls10MaxComputer.computeShuffleECDF(observations);

peakExtractorGLS10Max   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS10Max,true);
% Peaks from the threshold of the white noise CDF
peaksGLS10Max1          = peakExtractorGLS10Max.getIndicesOfSignificantExtrema(cdfGLS101Max(indexThresholdMax1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS10Max2          = peakExtractorGLS10Max.getIndicesOfSignificantExtrema(cdfGLS102Max(indexThresholdMax2)) + 1;

figure(5)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS10Max, 'k','linewidth',2);
plot(axisPeriod, cdfGLS101Max(indexThresholdMax1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, cdfGLS102Max(indexThresholdMax2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksGLS10Max1), peridogramGLS10Max(peaksGLS10Max1), 'or','linewidth',2);
plot(trialPeriods(peaksGLS10Max2), peridogramGLS10Max(peaksGLS10Max2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('Unnormalized F-Statistics','fontname','times','fontsize',20)
legend('GLS higher significant 10 sines periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compule Fourier peridogram pure sine + 9 harmonics. Stop at the minimum significant expansion length
typeOfFourier           = java_get("periodfinder.module.algos.FourierSeriesType","LOWER_LENGTH");
gls10MinComputer        = javaObject("periodfinder.module.algos.FourierSeriesPeridodogramLauncher",typeOfFourier, int32(10), ...
    myGridOfFrequencies, dates, int32(resetEveryCos), int32(numberOfThreads));
peridogramGLS10Min      = gls10MinComputer.computePeriodogram(observations);
cdfGLS101Min            = gls10MinComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
cdfGLS102Min            = gls10MinComputer.computeShuffleECDF(observations);

peakExtractorGLS10Min   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",peridogramGLS10Min,true);
% Peaks from the threshold of the white noise CDF
peaksGLS10Min1          = peakExtractorGLS10Min.getIndicesOfSignificantExtrema(cdfGLS101Min(indexThresholdMax1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksGLS10Min2          = peakExtractorGLS10Min.getIndicesOfSignificantExtrema(cdfGLS102Min(indexThresholdMax2)) + 1;

figure(6)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, peridogramGLS10Min, 'k','linewidth',2);
plot(axisPeriod, cdfGLS101Min(indexThresholdMax1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, cdfGLS102Min(indexThresholdMax2) * ones(size(axisPeriod)), '--k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksGLS10Min1), peridogramGLS10Min(peaksGLS10Min1), 'or','linewidth',2);
plot(trialPeriods(peaksGLS10Min2), peridogramGLS10Min(peaksGLS10Min2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('Unnormalized F-Statistics','fontname','times','fontsize',20)
legend('GLS lower significant 10 sines periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compute the Entropy peridogram
entropyComputer        = javaObject("periodfinder.module.algos.ConditionalEntropyPeriodogramLauncher",myGridOfFrequencies, ...
    int32(numberOfPhaseBins), int32(numberOfFluxBins), dates, int32(numberOfThreads));
entropyPeridogram      = entropyComputer.computePeriodogram(observations);
entropyCDF1            = entropyComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
entropyCDF2            = entropyComputer.computeShuffleECDF(observations);

peakExtractorEntropy   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",entropyPeridogram,false);
% Peaks from the threshold of the white noise CDF
peaksEntropy1          = peakExtractorEntropy.getIndicesOfSignificantExtrema(entropyCDF1(indexThresholdMin1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksEntropy2          = peakExtractorEntropy.getIndicesOfSignificantExtrema(entropyCDF2(indexThresholdMin2)) + 1;

figure(7)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, entropyPeridogram, 'k','linewidth',2);
plot(axisPeriod, entropyCDF1(indexThresholdMin1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, entropyCDF2(indexThresholdMin2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksEntropy1), entropyPeridogram(peaksEntropy1), 'or','linewidth',2);
plot(trialPeriods(peaksEntropy2), entropyPeridogram(peaksEntropy2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('Entropy','fontname','times','fontsize',20)
legend('Entropy periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compule Analysis of Variance (AoV) peridogram
aovComputer        = javaObject("periodfinder.module.algos.AnalysisOfVariancePeriodogramLauncher",myGridOfFrequencies, ...
    int32(numberOfPhaseBins), dates, int32(numberOfThreads));
aovPeridogram      = aovComputer.computePeriodogram(observations);
aovCDF1            = aovComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
aovCDF2            = aovComputer.computeShuffleECDF(observations);

peakExtractorAoV   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",aovPeridogram,true);
% Peaks from the threshold of the white noise CDF
peaksAoV1          = peakExtractorAoV.getIndicesOfSignificantExtrema(aovCDF1(indexThresholdMax1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksAoV2          = peakExtractorAoV.getIndicesOfSignificantExtrema(aovCDF2(indexThresholdMax2)) + 1;

figure(8)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, aovPeridogram, 'k','linewidth',2);
plot(axisPeriod, aovCDF1(indexThresholdMax1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, aovCDF2(indexThresholdMax2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksAoV1), aovPeridogram(peaksAoV1), 'or','linewidth',2);
plot(trialPeriods(peaksAoV2), aovPeridogram(peaksAoV2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('Entropy','fontname','times','fontsize',20)
legend('Analysis of Variance periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)

%% Compule Stetson peridogram
stetsonComputer        = javaObject("periodfinder.module.algos.StetsonPeriodogramLauncher",myGridOfFrequencies, dates, int32(numberOfThreads));
stesonPeridogram       = stetsonComputer.computePeriodogram(observations);
stesonCDF1             = stetsonComputer.computeWhiteNoiseECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));
stesonCDF2             = stetsonComputer.computeShuffleECDF(observations);

peakExtractorStetson   = javaObject("periodfinder.module.algos.SignificantPeakExtractor",stesonPeridogram,false);
% Peaks from the threshold of the white noise CDF
peaksStetson1          = peakExtractorStetson.getIndicesOfSignificantExtrema(stesonCDF1(indexThresholdMin1)) + 1;
% Peaks from the threshold of the shuffle CDF
peaksStetson2          = peakExtractorStetson.getIndicesOfSignificantExtrema(stesonCDF2(indexThresholdMin2)) + 1;

figure(9)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
plot(trialPeriods, stesonPeridogram, 'k','linewidth',2);
plot(axisPeriod, stesonCDF1(indexThresholdMin1) * ones(size(axisPeriod)), '--k','linewidth',2);
plot(axisPeriod, stesonCDF2(indexThresholdMin2) * ones(size(axisPeriod)), '-.k','linewidth',2);
theAxis = axis;
axis([trialPeriods(end),trialPeriods(1),0,theAxis(4)])
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':b','linewidth',2);
plot(halfTruePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':c','linewidth',2);
plot(trialPeriods(peaksStetson1), stesonPeridogram(peaksStetson1), 'or','linewidth',2);
plot(trialPeriods(peaksStetson2), stesonPeridogram(peaksStetson2), '+b','linewidth',2);
box('on')
set(gca,'xscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period [day]','fontname','times','fontsize',20)
ylabel('Entropy','fontname','times','fontsize',20)
legend('Stetson periodogram','3\sigma probability (Gaussian noise)','95% probability (Shuffling)',...
'True period','True period / 2','Significant peaks with Gaussian noise CDF', 'Significant peaks with shiffle CDF');
title(targetName,'fontname','times','fontsize',20)
