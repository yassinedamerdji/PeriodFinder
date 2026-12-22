package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.algos.FourierSeriesPeridodogramLauncher.RESET_COSINE_SINE_EVERY_DEFAULT;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import java.util.Arrays;

import org.junit.Test;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.tools.UsefulFunctions;

public class FixedFourierSeriesPeriodogramTest {

    /** A large tolerance */
    private static final double LARGE_TOLERANCE = 1e-6;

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
    public void testComputeECDFFundamental() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMC = 10;
        final long randomSeed = 0L;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);
        final FourierSeriesType theSeriesType = FourierSeriesType.FIXED_LENGTH;

        /* Mono-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares1 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates);
        final double[] ecdf1 = theLauncherLeastSquares1.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf1.length, numberOfMC);

        /* Multi-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares2 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, RESET_COSINE_SINE_EVERY_DEFAULT, numberOfThreads);
        final double[] ecdf2 = theLauncherLeastSquares2.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf2.length, numberOfMC);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares3 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars);
        final double[] ecdf3 = theLauncherLeastSquares3.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf3.length, numberOfMC);

        /* Compare the two peridogram */
        for (int index = 0; index < numberOfMC; index++) {
            assertEquals(ecdf1[index], ecdf2[index], EPSILON);
            assertEquals(ecdf1[index], ecdf3[index], EPSILON);
        }
    }

    /**
     * Test Test computePeriodogram method (fundamental + 1st harmonic)
     */
    @Test
    public void testComputePeriodogramFirstHarmonic() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);
        final double[] trialFrequencies = theFrequencyGrid.getTrialFrequencies();
        final int indexTrueFrequency = trialFrequencies.length / 2;
        final double trueFrequency = trialFrequencies[indexTrueFrequency];
        final double[] observations = makeSine(dates, trueFrequency);
        final FourierSeriesType theSeriesType = FourierSeriesType.FIXED_LENGTH;

        /* Mono-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares1 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 2, theFrequencyGrid, dates);
        final double[] peridogram1 = theLauncherLeastSquares1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares2 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 2, theFrequencyGrid, dates, RESET_COSINE_SINE_EVERY_DEFAULT, numberOfThreads);
        final double[] peridogram2 = theLauncherLeastSquares2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares3 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 2, theFrequencyGrid, dates, errorBars);
        final double[] peridogram3 = theLauncherLeastSquares3.computePeriodogram(observations);
        assertEquals(peridogram3.length, trialFrequencies.length);

        /* Compare the two peridograms */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
            assertEquals(peridogram1[index], peridogram3[index], EPSILON);
        }
    }

    /**
     * Test computePeriodogram method (fundamental)
     */
    @Test
    public void testComputePeriodogramFundamental() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1, 1);
        final double[] trialFrequencies = theFrequencyGrid.getTrialFrequencies();
        final int indexTrueFrequency = trialFrequencies.length / 2;
        final double trueFrequency = trialFrequencies[indexTrueFrequency];
        final double[] observations = makeSine(dates, trueFrequency);
        final FourierSeriesType theSeriesType = FourierSeriesType.FIXED_LENGTH;

        /* Mono-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares1 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates);
        final double[] peridogram1 = theLauncherLeastSquares1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares2 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates,
                FourierSeriesPeridodogramLauncher.RESET_COSINE_SINE_EVERY_DEFAULT, numberOfThreads);
        final double[] peridogram2 = theLauncherLeastSquares2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares3 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars);
        final double[] peridogram3 = theLauncherLeastSquares3.computePeriodogram(observations);
        assertEquals(peridogram3.length, trialFrequencies.length);

        /* Compare the two peridogram */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
            assertEquals(peridogram1[index], peridogram3[index], EPSILON);
        }

        /* With reset frequencies */
        final int numberOfresetCos = 10000;
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares4 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, numberOfresetCos);
        final double[] peridogram4 = theLauncherLeastSquares4.computePeriodogram(observations);
        assertEquals(peridogram4.length, trialFrequencies.length);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares5 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos);
        final double[] peridogram5 = theLauncherLeastSquares5.computePeriodogram(observations);
        assertEquals(peridogram5.length, trialFrequencies.length);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares6 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos, numberOfThreads);
        final double[] peridogram6 = theLauncherLeastSquares6.computePeriodogram(observations);
        assertEquals(peridogram6.length, trialFrequencies.length);

        /* Bad number of threads */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares7 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos, 0);
        final double[] peridogram7 = theLauncherLeastSquares7.computePeriodogram(observations);
        assertEquals(peridogram7.length, trialFrequencies.length);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares8 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, numberOfresetCos, 0);
        final double[] peridogram8 = theLauncherLeastSquares8.computePeriodogram(observations);
        assertEquals(peridogram8.length, trialFrequencies.length);

        /*
         * Compare the two peridograms: skip the true frequency because the value is
         * very large
         */
        for (int index = 0; index < indexTrueFrequency; index++) {
            assertEquals(peridogram1[index], peridogram4[index], LARGE_TOLERANCE);
            assertEquals(peridogram4[index], peridogram5[index], EPSILON);
            assertEquals(peridogram4[index], peridogram6[index], LARGE_TOLERANCE);
            assertEquals(peridogram4[index], peridogram7[index], EPSILON);
            assertEquals(peridogram4[index], peridogram8[index], EPSILON);
        }
        for (int index = indexTrueFrequency + 1; index < trialFrequencies.length - 1; index++) {
            assertEquals(peridogram1[index], peridogram4[index], LARGE_TOLERANCE);
            assertEquals(peridogram4[index], peridogram5[index], EPSILON);
            assertEquals(peridogram4[index], peridogram6[index], LARGE_TOLERANCE);
            assertEquals(peridogram4[index], peridogram7[index], EPSILON);
            assertEquals(peridogram4[index], peridogram8[index], EPSILON);
        }
    }

    /**
     * Test computePeriodogram method (fundamental) with shorted step of frequencies
     */
    @Test
    public void testComputePeriodogramFundamental2() throws InterruptedException {

        final int numberOfThreads = 4;
        final int numberOfMeasurements = 1 << 7;
        final double stepTime = 1.;
        final double[] dates = makeDates(numberOfMeasurements, stepTime);
        final FrequencyGrid theFrequencyGrid = new FrequencyGrid(dates, 1);
        final double[] trialFrequencies = theFrequencyGrid.getTrialFrequencies();
        final int indexTrueFrequency = trialFrequencies.length / 2;
        final double trueFrequency = trialFrequencies[indexTrueFrequency];
        final double[] observations = makeSine(dates, trueFrequency);
        final FourierSeriesType theSeriesType = FourierSeriesType.FIXED_LENGTH;

        /* Mono-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, numberOfThreads);
        final double[] peridogram = theLauncherLeastSquares.computePeriodogram(observations);
        assertEquals(peridogram.length, trialFrequencies.length);
    }

    /**
     * Test testComputeShuffleCDF method (fundamental)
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
        final FourierSeriesType theSeriesType = FourierSeriesType.FIXED_LENGTH;

        /* Mono-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares1 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates);
        final double[] cdf1 = theLauncherLeastSquares1.computeShuffleECDF(observations);
        assertEquals(cdf1.length, numberOfObservationsMinusOne);

        /* Multi-thread */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares2 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates,
                FourierSeriesPeridodogramLauncher.RESET_COSINE_SINE_EVERY_DEFAULT, numberOfThreads);
        final double[] cdf2 = theLauncherLeastSquares2.computeShuffleECDF(observations);
        assertEquals(cdf2.length, numberOfObservationsMinusOne);

        /* Mono-thread with errorBars */
        final double[] errorBars = new double[numberOfMeasurements];
        Arrays.fill(errorBars, 1.);
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares3 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars);
        final double[] cdf3 = theLauncherLeastSquares3.computeShuffleECDF(observations);
        assertEquals(cdf3.length, numberOfObservationsMinusOne);

        /* Compare the two peridogram */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf1[index], cdf2[index], EPSILON);
            assertEquals(cdf1[index], cdf3[index], EPSILON);
        }

        /* With reset frequencies */
        final int numberOfresetCos = 10000;
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares4 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, numberOfresetCos);
        final double[] cdf4 = theLauncherLeastSquares4.computeShuffleECDF(observations);
        assertEquals(cdf4.length, numberOfObservationsMinusOne);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares5 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos);
        final double[] cdf5 = theLauncherLeastSquares5.computeShuffleECDF(observations);
        assertEquals(cdf5.length, numberOfObservationsMinusOne);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares6 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos, numberOfThreads);
        final double[] cdf6 = theLauncherLeastSquares6.computeShuffleECDF(observations);
        assertEquals(cdf6.length, numberOfObservationsMinusOne);

        /* Bad number of threads */
        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares7 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, errorBars, numberOfresetCos, 0);
        final double[] cdf7 = theLauncherLeastSquares7.computeShuffleECDF(observations);
        assertEquals(cdf7.length, numberOfObservationsMinusOne);

        final FourierSeriesPeridodogramLauncher theLauncherLeastSquares8 = new FourierSeriesPeridodogramLauncher(
                theSeriesType, 1, theFrequencyGrid, dates, numberOfresetCos, 0);
        final double[] cdf8 = theLauncherLeastSquares8.computeShuffleECDF(observations);
        assertEquals(cdf8.length, numberOfObservationsMinusOne);

        /*
         * Compare the two peridograms: skip the true frequency because the value is
         * very large
         */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf4[index], cdf5[index], EPSILON);
            assertEquals(cdf4[index], cdf7[index], EPSILON);
            assertEquals(cdf4[index], cdf8[index], EPSILON);
        }
    }
}
