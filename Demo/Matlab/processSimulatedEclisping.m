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
% For this demo, we run with a small number. We recommend more than 10000
% realizations.
numberOfMonteCarloRealisations = 1000;
axisProba           = (1 : numberOfMonteCarloRealisations)' / numberOfMonteCarloRealisations;
indexThreshold      = round(threshold * numberOfMonteCarloRealisations);
N_BINS              = 10;

cadence             = 0.015;
dates               = [-100; -50 ;( 0: cadence : 25)'; 50; (500 : cadence : 525)'; 600; (1000: cadence : 1025)'; 1050; 1100];
%dates               = [( 0: cadence : 25)'; (500 : cadence : 525)'; (1000: cadence : 1025)'];
truePeriod          = 3 * 0.95;
noise               = 0.0;
errorBars           = noise * ones(size(dates));

%% Simulate EA with an articial trend
rng(0);
observationsEA      = zeros(size(dates));
sigma               = 5 * cadence;
twoSquareSigma      = 2 * sigma* sigma;
x0                  = 0;
while (x0           < dates(end))
    deltaDates      = dates - x0;
    observationsEA  = observationsEA + 1 - 0.5 * exp(-deltaDates .* deltaDates / twoSquareSigma);
    x0              = x0 + truePeriod;
end
clear deltaDates

observationsEA      = observationsEA + errorBars .* randn(size(dates));
observationsEA      = observationsEA + (-0.005 * dates);

%% simulate EW with an articial trend
observationsEW      = 360 + 3 * cos(2 * pi * dates / truePeriod) - 5* sin(2 * pi * dates / truePeriod) + errorBars .* randn(size(dates));
observationsEW      = observationsEW + (-0.005 * dates);

%% Plot phase folded curves
phases1 = dates / truePeriod;
phases1 = phases1 - floor(phases1);
phases2 = dates / 0.95 / (max(dates) - min(dates));
phases2 = phases2 - floor(phases2);

figure(1)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on

subplot(2,3,1)
hold on
plot(dates, observationsEA, '.k')
box('on')
theAxis = axis;
axis([dates(1),dates(end),theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
ylabel('Flux','fontname','times','fontsize',16)

subplot(2,3,2)
hold on
plot(phases1, observationsEA, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)

subplot(2,3,3)
hold on
plot(phases2, observationsEA, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)

sgtitle('EA','fontname','times','fontsize',20,'fontweight','bold')

figure(2)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])

subplot(2,3,1)
hold on
plot(dates, observationsEW, '.k')
box('on')
theAxis = axis;
axis([dates(1),dates(end),theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
ylabel('Flux','fontname','times','fontsize',16)

subplot(2,3,2)
hold on
plot(phases1, observationsEW, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)

subplot(2,3,3)
hold on
plot(phases2, observationsEW, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)

sgtitle('EW','fontname','times','fontsize',20,'fontweight','bold')

%% Apply detrendind
[detrendedDatesEA, detrendedFluxEA, detrendedFluxErrorEA] = detrendFlux(dates,observationsEA, errorBars, truePeriod);
[detrendedDatesEW, detrendedFluxEW, detrendedFluxErrorEW] = detrendFlux(dates,observationsEW, errorBars, truePeriod);

phases1 = detrendedDatesEA / truePeriod;
phases1 = phases1 - floor(phases1);
phases2 = detrendedDatesEA / 0.95 / (max(dates) - min(dates));
phases2 = phases2 - floor(phases2);

figure(1)
subplot(2,3,4)
hold on
plot(detrendedDatesEA, detrendedFluxEA, '.k')
box('on')
theAxis = axis;
axis([dates(1),dates(end),theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
ylabel('Normalized Flux','fontname','times','fontsize',16)
xlabel('dates (days)','fontname','times','fontsize',16)

subplot(2,3,5)
hold on
plot(phases1, detrendedFluxEA, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
xlabel('\Phi','fontname','times','fontsize',16)

subplot(2,3,6)
hold on
plot(phases2, detrendedFluxEA, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
xlabel('\Phi','fontname','times','fontsize',16)

phases1 = detrendedDatesEW / truePeriod;
phases1 = phases1 - floor(phases1);
phases2 = detrendedDatesEW / 0.95 / (max(dates) - min(dates));
phases2 = phases2 - floor(phases2);

figure(2)
subplot(2,3,4)
hold on
plot(detrendedDatesEW, detrendedFluxEW, '.k')
box('on')
theAxis = axis;
axis([dates(1),dates(end),theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
ylabel('Normalized Flux','fontname','times','fontsize',16)
xlabel('dates (days)','fontname','times','fontsize',16)

subplot(2,3,5)
hold on
plot(phases1, detrendedFluxEW, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
xlabel('\Phi','fontname','times','fontsize',16)

subplot(2,3,6)
hold on
plot(phases2, detrendedFluxEW, '.k')
box on
axis([0,1,theAxis(3),theAxis(4)])
set(gca,'fontname','times','fontsize',16)
xlabel('\Phi','fontname','times','fontsize',16)

%% The grid of trial frequencies
myGridOfFrequencies = FrequencyGrid(dates,highestPeriodFactor,highestFrequency,100);
trialFrequencies    = myGridOfFrequencies.getTrialFrequencies();
trialPeriods        = 1. ./ trialFrequencies;
logMinPeriod        = log10(trialPeriods(end));
logMaxPeriod        = log10(trialPeriods(1));
axisPeriod          = 10. .^ (logMinPeriod : (logMaxPeriod - logMinPeriod) / 100 : logMaxPeriod)';

%% Stetson EA with trend
stetsonComputerEA1  = StetsonPeriodogramLauncher(myGridOfFrequencies, dates, int32(numberOfThreads));
peridogramStesonEA1 = stetsonComputerEA1.computePeriodogram(observationsEA);
cdfStetsonEA1      = stetsonComputerEA1.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% Stetson EA detrended
stetsonComputerEA2  = StetsonPeriodogramLauncher(myGridOfFrequencies, detrendedDatesEA, int32(numberOfThreads));
peridogramStesonEA2 = stetsonComputerEA2.computePeriodogram(detrendedFluxEA);
cdfStetsonEA2      = stetsonComputerEA2.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(3)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
subplot(1,2,1)
hold on
plot(trialPeriods, peridogramStesonEA1, 'b','linewidth',2);
plot(axisPeriod, cdfStetsonEA1(indexThreshold) * ones(size(axisPeriod)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
axis([trialPeriods(end),trialPeriods(1),theAxis(3),theAxis(4)])
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('Stetson statistics','fontname','times','fontsize',20)
title('With trend','fontname','times','fontsize',20)
legend('Periodogram','3\sigma probability','True period')
%legend('Periodogram','True period')

subplot(1,2,2)
hold on
plot(trialPeriods, peridogramStesonEA2, 'b','linewidth',2);
plot(axisPeriod, cdfStetsonEA2(indexThreshold) * ones(size(axisPeriod)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
axis([trialPeriods(end),trialPeriods(1),theAxis(3),theAxis(4)])
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('Stetson statistics','fontname','times','fontsize',20)
title('Detrended','fontname','times','fontsize',20)
legend('Periodogram','3\sigma probability','True period')
%legend('Periodogram','True period')
sgtitle('EA - Stetson','fontname','times','fontsize',20,'fontweight','bold')

%% AoV EW with trend
stetsonComputerEW1  = StetsonPeriodogramLauncher(myGridOfFrequencies, dates, int32(numberOfThreads));
peridogramStesonEW1 = stetsonComputerEW1.computePeriodogram(observationsEW);
cdfStetsonEW1      = stetsonComputerEW1.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

%% AoV EW detrended
stetsonComputerEW2  = StetsonPeriodogramLauncher(myGridOfFrequencies, detrendedDatesEW, int32(numberOfThreads));
peridogramStesonEW2 = stetsonComputerEW2.computePeriodogram(detrendedFluxEW);
cdfStetsonEW2       = stetsonComputerEW2.computeECDF(int32(numberOfMonteCarloRealisations), int64(randomSeed));

figure(4)
clf
set(gcf,'units','normalized','outerposition',[0,0,1,1])
hold on
subplot(1,2,1)
hold on
plot(trialPeriods, peridogramStesonEW1, 'b','linewidth',2);
plot(axisPeriod, cdfStetsonEW1(indexThreshold) * ones(size(axisPeriod)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
axis([trialPeriods(end),trialPeriods(1),theAxis(3),theAxis(4)])
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-statistics','fontname','times','fontsize',20)
title('With trend','fontname','times','fontsize',20)
legend('Periodogram','3\sigma probability','True period')
%legend('Periodogram','True period')

subplot(1,2,2)
hold on
plot(trialPeriods, peridogramStesonEW2, 'b','linewidth',2);
plot(axisPeriod, cdfStetsonEA2(indexThreshold) * ones(size(axisPeriod)), 'r','linewidth',2);
theAxis = axis;
plot(truePeriod * ones(size(axisPeriod)),(0 : theAxis(4) / 100 : theAxis(4))', ':k','linewidth',2);
box('on')
axis([trialPeriods(end),trialPeriods(1),theAxis(3),theAxis(4)])
set(gca,'xscale','log','yscale','log','linewidth',2,'fontname','times','fontsize',20)
xlabel('Period (day)','fontname','times','fontsize',20)
ylabel('F-statistics','fontname','times','fontsize',20)
title('Detrended','fontname','times','fontsize',20)
legend('Periodogram','3\sigma probability','True period')
%legend('Periodogram','True period')
sgtitle('EW - AoV','fontname','times','fontsize',20,'fontweight','bold')