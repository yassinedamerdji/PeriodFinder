package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.algos.FourierSeriesPeridodogramLauncher.RESET_COSINE_SINE_EVERY_DEFAULT;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import java.util.Arrays;

import org.junit.Test;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.kepler.PrecomputedTrueAnomalies;
import periodfinder.module.tools.UsefulFunctions;

public class SemiKeplerianPeriodogramTest {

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
     * Test computeECDF method (fundamental)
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
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares1 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates);
        final double[] ecdf1 = theLauncherLeastSquares1.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf1.length, numberOfMC);

        /* Multi-thread */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares2 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, new PrecomputedTrueAnomalies(), RESET_COSINE_SINE_EVERY_DEFAULT,
                numberOfThreads);
        final double[] ecdf2 = theLauncherLeastSquares2.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf2.length, numberOfMC);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares3 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars);
        final double[] ecdf3 = theLauncherLeastSquares3.computeWhiteNoiseECDF(numberOfMC, randomSeed);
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
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares1 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates);
        final double[] peridogram1 = theLauncherLeastSquares1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares2 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, new PrecomputedTrueAnomalies(), RESET_COSINE_SINE_EVERY_DEFAULT,
                numberOfThreads);
        final double[] peridogram2 = theLauncherLeastSquares2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares3 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars);
        final double[] peridogram3 = theLauncherLeastSquares3.computePeriodogram(observations);
        assertEquals(peridogram3.length, trialFrequencies.length);

        /* Mono-thread with tables */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares4 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, new PrecomputedTrueAnomalies());
        final double[] peridogram4 = theLauncherLeastSquares4.computePeriodogram(observations);
        assertEquals(peridogram4.length, trialFrequencies.length);

        /* Compare the three peridograms */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
            assertEquals(peridogram1[index], peridogram3[index], EPSILON);
            assertEquals(peridogram1[index], peridogram4[index], EPSILON);
        }

        /* With tables with reset frequencies */
        final int nResetTrigonometry = 10000;
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares5 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, nResetTrigonometry);
        final double[] peridogram5 = theLauncherLeastSquares5.computePeriodogram(observations);
        assertEquals(peridogram5.length, trialFrequencies.length);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares6 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, nResetTrigonometry);
        final double[] peridogram6 = theLauncherLeastSquares6.computePeriodogram(observations);
        assertEquals(peridogram6.length, trialFrequencies.length);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares7 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, nResetTrigonometry, numberOfThreads);
        final double[] peridogram7 = theLauncherLeastSquares7.computePeriodogram(observations);
        assertEquals(peridogram7.length, trialFrequencies.length);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares8 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, nResetTrigonometry, numberOfThreads);
        final double[] peridogram8 = theLauncherLeastSquares8.computePeriodogram(observations);
        assertEquals(peridogram8.length, trialFrequencies.length);

        /* Compare the two peridograms */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram5[index], peridogram6[index], EPSILON);
            assertEquals(peridogram7[index], peridogram8[index], EPSILON);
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

        /* Mono-thread */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares1 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates);
        final double[] cdf1 = theLauncherLeastSquares1.computeShuffleECDF(observations);
        assertEquals(cdf1.length, numberOfObservationsMinusOne);

        /* Multi-thread */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares2 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, new PrecomputedTrueAnomalies(), RESET_COSINE_SINE_EVERY_DEFAULT,
                numberOfThreads);
        final double[] cdf2 = theLauncherLeastSquares2.computeShuffleECDF(observations);
        assertEquals(cdf2.length, numberOfObservationsMinusOne);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares3 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars);
        final double[] cdf3 = theLauncherLeastSquares3.computeShuffleECDF(observations);
        assertEquals(cdf3.length, numberOfObservationsMinusOne);

        /* Mono-thread with tables */
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares4 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, new PrecomputedTrueAnomalies());
        final double[] cdf4 = theLauncherLeastSquares4.computeShuffleECDF(observations);
        assertEquals(cdf4.length, numberOfObservationsMinusOne);

        /* Compare the three peridograms */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf1[index], cdf2[index], EPSILON);
            assertEquals(cdf1[index], cdf3[index], EPSILON);
            assertEquals(cdf1[index], cdf4[index], EPSILON);
        }

        /* With tables with reset frequencies */
        final int nResetTrigonometry = 10000;
        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares5 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, nResetTrigonometry);
        final double[] cdf5 = theLauncherLeastSquares5.computeShuffleECDF(observations);
        assertEquals(cdf5.length, numberOfObservationsMinusOne);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares6 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, nResetTrigonometry);
        final double[] cdf6 = theLauncherLeastSquares6.computeShuffleECDF(observations);
        assertEquals(cdf6.length, numberOfObservationsMinusOne);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares7 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, errorBars, nResetTrigonometry, numberOfThreads);
        final double[] cdf7 = theLauncherLeastSquares7.computeShuffleECDF(observations);
        assertEquals(cdf7.length, numberOfObservationsMinusOne);

        final SemiKeplerianPeriodogramLauncher theLauncherLeastSquares8 = new SemiKeplerianPeriodogramLauncher(
                theFrequencyGrid, dates, nResetTrigonometry, numberOfThreads);
        final double[] cdf8 = theLauncherLeastSquares8.computeShuffleECDF(observations);
        assertEquals(cdf8.length, numberOfObservationsMinusOne);

        /* Compare the two peridograms */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf5[index], cdf6[index], EPSILON);
            assertEquals(cdf7[index], cdf8[index], EPSILON);
        }
    }
}
