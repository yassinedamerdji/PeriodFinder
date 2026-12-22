package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import java.util.Arrays;

import org.junit.Test;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.tools.UsefulFunctions;

public class AoVPeriodogramTest {

    private static final int NUMBER_OF_BINS = 4;

    /**
     * Create an array of regularly sampled dates.
     *
     * @param numberOfMeasurements : the number of dates.
     * @param stepTime             : the sampling step.
     *
     * @return dates : the array of regularly sampled dates.
     */
    private double[] makeDates(final int numberOfMeasurements, final double stepTime) {

        final double[] dates = new double[numberOfMeasurements];
        for (int index = 0; index < numberOfMeasurements; index++) {
            dates[index] = index * stepTime;
        }

        return dates;
    }

    /**
     * Create a noiseless sine function.
     *
     * @param dates     : the observation dates.
     * @param frequency : the sine function frequency.
     *
     * @return observations : the noiseless sine function.
     */
    private double[] makeSine(final double[] dates, final double frequency) {

        final double twoPiFrequency = UsefulFunctions.TWO_PI * frequency;
        final double[] observations = new double[dates.length];
        for (int index = 0; index < dates.length; index++) {
            observations[index] = Math.sin(twoPiFrequency * dates[index]);
        }

        return observations;
    }

    /**
     * Test computeECDF method
     */
    @Test
    public void testComputeECDF() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMC = 10;
        final long randomSeed = 0L;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);

        /* Mono-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV1 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates);
        final double[] ecdf1 = theLauncherAoV1.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf1.length, numberOfMC);

        /* Multi-thread - unit weights */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV2 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, numberOfThreads);
        final double[] ecdf2 = theLauncherAoV2.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf2.length, numberOfMC);

        /* Compare the two ECDFs - unit weights */
        for (int index = 0; index < numberOfMC; index++) {
            assertEquals(ecdf1[index], ecdf2[index], EPSILON);
        }

        /* Mono-thread - weighted */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV3 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars);
        final double[] ecdf3 = theLauncherAoV3.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf3.length, numberOfMC);

        /* Multi-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV4 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars, numberOfThreads);
        final double[] ecdf4 = theLauncherAoV4.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf4.length, numberOfMC);

        /* Compare the two ECDFs */
        for (int index = 0; index < numberOfMC; index++) {
            assertEquals(ecdf1[index], ecdf3[index], EPSILON);
            assertEquals(ecdf2[index], ecdf4[index], EPSILON);
            assertEquals(ecdf3[index], ecdf4[index], EPSILON);
        }
    }

    /**
     * Test Test computePeriodogram method
     */
    @Test
    public void testComputePeriodogram() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);
        final double[] trialFrequencies = theFrequencyGrid.getTrialFrequencies();
        final int indexTrueFrequency = trialFrequencies.length / 2;
        final double trueFrequency = trialFrequencies[indexTrueFrequency];
        final double[] observations = makeSine(dates, trueFrequency);

        /* Mono-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV1 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates);
        final double[] peridogram1 = theLauncherAoV1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV2 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, numberOfThreads);
        final double[] peridogram2 = theLauncherAoV2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Mono-thread with error bars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV3 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars);
        final double[] peridogram3 = theLauncherAoV3.computePeriodogram(observations);
        assertEquals(peridogram3.length, trialFrequencies.length);

        /* Multi-threads with error bars */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV4 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars, numberOfThreads);
        final double[] peridogram4 = theLauncherAoV4.computePeriodogram(observations);
        assertEquals(peridogram4.length, trialFrequencies.length);

        /* Compare the two periodogram */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
            assertEquals(peridogram1[index], peridogram3[index], EPSILON);
            assertEquals(peridogram1[index], peridogram4[index], EPSILON);
        }
    }

    /**
     * Test Test ComputeShuffleCDF method
     */
    @Test
    public void testComputeShuffleCDF() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);
        final double[] trialFrequencies = theFrequencyGrid.getTrialFrequencies();
        final int indexTrueFrequency = trialFrequencies.length / 2;
        final double trueFrequency = trialFrequencies[indexTrueFrequency];
        final double[] observations = makeSine(dates, trueFrequency);
        final int numberOfObservationsMinusOne = observations.length - 1;

        /* Null case */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV0 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates);
        final double[] cdf0 = theLauncherAoV0.computeShuffleECDF(observations, 0);
        assertEquals(cdf0, null);

        /* Mono-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV1 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates);
        final double[] cdf1 = theLauncherAoV1.computeShuffleECDF(observations);
        assertEquals(cdf1.length, numberOfObservationsMinusOne);

        /* Multi-thread */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV2 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, numberOfThreads);
        final double[] cdf2 = theLauncherAoV2.computeShuffleECDF(observations);
        assertEquals(cdf2.length, numberOfObservationsMinusOne);

        /* Mono-thread with error bars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV3 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars);
        final double[] cdf3 = theLauncherAoV3.computeShuffleECDF(observations);
        assertEquals(cdf3.length, numberOfObservationsMinusOne);

        /* Multi-threads with error bars */
        final AnalysisOfVariancePeriodogramLauncher theLauncherAoV4 = new AnalysisOfVariancePeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_BINS, dates, errorBars, numberOfThreads);
        final double[] cdf4 = theLauncherAoV4.computeShuffleECDF(observations);
        assertEquals(cdf4.length, numberOfObservationsMinusOne);

        /* Mono-thread with more observations */
        final double[] cdf5 = theLauncherAoV1.computeShuffleECDF(observations, observations.length + 1);
        assertEquals(cdf5.length, numberOfObservationsMinusOne);

        /* Compare the two periodogram */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf1[index], cdf2[index], EPSILON);
            assertEquals(cdf1[index], cdf3[index], EPSILON);
            assertEquals(cdf1[index], cdf4[index], EPSILON);
            assertEquals(cdf1[index], cdf5[index], EPSILON);
        }
    }
}
