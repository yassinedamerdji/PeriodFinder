package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import java.util.Arrays;

import org.junit.Test;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.tools.UsefulFunctions;

public class StetsonPeriodogramTest {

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
        final StetsonPeriodogramLauncher theLauncherStetson1 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates);
        final double[] ecdf1 = theLauncherStetson1.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf1.length, numberOfMC);

        /* Multi-thread */
        final StetsonPeriodogramLauncher theLauncherStetson2 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                numberOfThreads);
        final double[] ecdf2 = theLauncherStetson2.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf2.length, numberOfMC);

        /* Mono-thread with error bars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final StetsonPeriodogramLauncher theLauncherStetson3 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                errorBars);
        final double[] ecdf3 = theLauncherStetson3.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf3.length, numberOfMC);

        /* Compare the two peridogram */
        for (int index = 0; index < numberOfMC; index++) {
            assertEquals(ecdf1[index], ecdf2[index], EPSILON);
            assertEquals(ecdf1[index], ecdf3[index], EPSILON);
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
        final StetsonPeriodogramLauncher theLauncherStetson1 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates);
        final double[] peridogram1 = theLauncherStetson1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final StetsonPeriodogramLauncher theLauncherStetson2 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                numberOfThreads);
        final double[] peridogram2 = theLauncherStetson2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Mono-thread with error bars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final StetsonPeriodogramLauncher theLauncherStetson3 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                errorBars);
        final double[] peridogram3 = theLauncherStetson3.computePeriodogram(observations);
        assertEquals(peridogram3.length, trialFrequencies.length);

        /* Mono-thread with error bars */
        final StetsonPeriodogramLauncher theLauncherStetson4 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                errorBars, numberOfThreads);
        final double[] peridogram4 = theLauncherStetson4.computePeriodogram(observations);
        assertEquals(peridogram4.length, trialFrequencies.length);

        /* Compare the two peridogram */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
            assertEquals(peridogram1[index], peridogram3[index], EPSILON);
            assertEquals(peridogram1[index], peridogram4[index], EPSILON);
        }

        /* Case where we have less frequencies than threads */
        final double[] dates2 = new double[] { 0., 1., 2. };
        final double[] observations2 = dates2;
        final FrequencyGrid theFrequencyGrid2 = new FrequencyGrid(dates2, 1., 0.2, 1.); // 0 frequencies
        final StetsonPeriodogramLauncher theLauncherStetson5 = new StetsonPeriodogramLauncher(theFrequencyGrid2, dates2,
                errorBars, numberOfThreads);
        final double[] peridogram5 = theLauncherStetson5.computePeriodogram(observations2);
        assertEquals(peridogram5.length, 0);

        final FrequencyGrid theFrequencyGrid3 = new FrequencyGrid(dates2, 1.0);
        final StetsonPeriodogramLauncher theLauncherStetson6 = new StetsonPeriodogramLauncher(theFrequencyGrid3, dates2,
                errorBars, numberOfThreads);
        final double[] peridogram6 = theLauncherStetson6.computePeriodogram(observations2);
        assertEquals(peridogram6.length, 1);

        /* length(observations) different than length(dates) */
        final double[] peridogram7 = theLauncherStetson6.computePeriodogram(observations);
        assertEquals(peridogram7, null);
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

        /* Mono-thread */
        final StetsonPeriodogramLauncher theLauncherStetson1 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates);
        final double[] cdf1 = theLauncherStetson1.computeShuffleECDF(observations);
        assertEquals(cdf1.length, numberOfObservationsMinusOne);

        /* Multi-thread */
        final StetsonPeriodogramLauncher theLauncherStetson2 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                numberOfThreads);
        final double[] cdf2 = theLauncherStetson2.computeShuffleECDF(observations);
        assertEquals(cdf2.length, numberOfObservationsMinusOne);

        /* Mono-thread with error bars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final StetsonPeriodogramLauncher theLauncherStetson3 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                errorBars);
        final double[] cdf3 = theLauncherStetson3.computeShuffleECDF(observations);
        assertEquals(cdf3.length, numberOfObservationsMinusOne);

        /* Mono-thread with error bars */
        final StetsonPeriodogramLauncher theLauncherStetson4 = new StetsonPeriodogramLauncher(theFrequencyGrid, dates,
                errorBars, numberOfThreads);
        final double[] cdf4 = theLauncherStetson4.computeShuffleECDF(observations);
        assertEquals(cdf4.length, numberOfObservationsMinusOne);

        /* Compare the two CDFs */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf1[index], cdf2[index], EPSILON);
            assertEquals(cdf1[index], cdf3[index], EPSILON);
            assertEquals(cdf1[index], cdf4[index], EPSILON);
        }

        /* Case where we have less frequencies than threads */
        final double[] dates2 = new double[] { 0., 1., 2. };
        final FrequencyGrid theFrequencyGrid2 = new FrequencyGrid(dates2, 1.0);
        final StetsonPeriodogramLauncher theLauncherStetson6 = new StetsonPeriodogramLauncher(theFrequencyGrid2, dates2,
                errorBars, numberOfThreads);
        /* length(observations) different than length(dates) */
        final double[] cdf5 = theLauncherStetson6.computeShuffleECDF(observations);
        assertEquals(cdf5, null);
    }
}
