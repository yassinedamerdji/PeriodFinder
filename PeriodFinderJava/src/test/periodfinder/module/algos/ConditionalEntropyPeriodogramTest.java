package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import org.junit.Test;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.tools.UsefulFunctions;

public class ConditionalEntropyPeriodogramTest {

    private static final int NUMBER_OF_PHASE_BINS = 8;

    private static final int NUMBER_OF_FLUX_BINS = 5;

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
        final ConditionalEntropyPeriodogramLauncher theLauncherAoV1 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates);
        final double[] ecdf1 = theLauncherAoV1.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf1.length, numberOfMC);

        /* Multi-thread */
        final ConditionalEntropyPeriodogramLauncher theLauncherAoV2 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates, numberOfThreads);
        final double[] ecdf2 = theLauncherAoV2.computeWhiteNoiseECDF(numberOfMC, randomSeed);
        assertEquals(ecdf2.length, numberOfMC);

        /* Compare the two peridogram */
        for (int index = 0; index < numberOfMC; index++) {
            assertEquals(ecdf1[index], ecdf2[index], EPSILON);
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
        final ConditionalEntropyPeriodogramLauncher theLauncherAoV1 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates);
        final double[] peridogram1 = theLauncherAoV1.computePeriodogram(observations);
        assertEquals(peridogram1.length, trialFrequencies.length);

        /* Multi-thread */
        final ConditionalEntropyPeriodogramLauncher theLauncherAoV2 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates, numberOfThreads);
        final double[] peridogram2 = theLauncherAoV2.computePeriodogram(observations);
        assertEquals(peridogram2.length, trialFrequencies.length);

        /* Compare the two peridogram */
        for (int index = 0; index < trialFrequencies.length; index++) {
            assertEquals(peridogram1[index], peridogram2[index], EPSILON);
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
        final ConditionalEntropyPeriodogramLauncher theLauncher0 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates);
        final double[] cdf0 = theLauncher0.computeShuffleECDF(observations, 0);
        assertEquals(cdf0, null);

        /* Mono-thread */
        final ConditionalEntropyPeriodogramLauncher theLauncher1 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates);
        final double[] cdf1 = theLauncher1.computeShuffleECDF(observations);
        assertEquals(cdf1.length, numberOfObservationsMinusOne);

        /* Multi-thread */
        final ConditionalEntropyPeriodogramLauncher theLauncher2 = new ConditionalEntropyPeriodogramLauncher(
                theFrequencyGrid, NUMBER_OF_PHASE_BINS, NUMBER_OF_FLUX_BINS, dates, numberOfThreads);
        final double[] cdf2 = theLauncher2.computeShuffleECDF(observations);
        assertEquals(cdf2.length, numberOfObservationsMinusOne);

        /* Compare the two peridogram */
        for (int index = 0; index < numberOfObservationsMinusOne; index++) {
            assertEquals(cdf1[index], cdf2[index], EPSILON);
        }
    }
}
