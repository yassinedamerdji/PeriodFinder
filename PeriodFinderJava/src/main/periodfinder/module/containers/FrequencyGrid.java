package periodfinder.module.containers;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

public final class FrequencyGrid {

    /** The highest frequency */
    private final double nyquistFrequency;

    /** The total time span */
    private final double totalTimeSpan;

    /** The lowest frequency */
    private final double lowestFrequency;

    /** The step of frequency */
    private final double stepOfFrequency;

    /** The lowest frequency */
    private final double highestFrequency;

    /** The number of trial frequencies */
    private final int numberOfTrialFrequencies;

    /**
     * Class constructor
     *
     * @param inputDates
     * @param inputLowestFrequencyFactor
     * @param inputStepFrequencyFactor
     * @param inputHighestFrequency
     */
    public FrequencyGrid(final double[] inputDates, final double inputHighestFrequency) {

        /* Copy dates and sort them */
        final double[] deltaDates = new double[inputDates.length];
        System.arraycopy(inputDates, 0, deltaDates, 0, inputDates.length);
        Arrays.sort(deltaDates);

        /* The total time span and the lowest frequency */
        totalTimeSpan = deltaDates[inputDates.length - 1] - deltaDates[0];
        lowestFrequency = 1. / totalTimeSpan;
        stepOfFrequency = 1. / totalTimeSpan;

        double previousValue = deltaDates[0];

        for (int index = 1; index < deltaDates.length; index++) {
            final double currentValue = deltaDates[index];
            deltaDates[index] = currentValue - previousValue;
            previousValue = currentValue;
        }

        double samplingStep = deltaDates[1];

        for (int index = 2; index < deltaDates.length; index++) {
            samplingStep = UsefulFunctions.computeGCD(samplingStep, deltaDates[index]);
        }

        nyquistFrequency = 0.5 / samplingStep;

        if (nyquistFrequency > inputHighestFrequency) {
            highestFrequency = inputHighestFrequency;
        } else {
            highestFrequency = nyquistFrequency;
        }

        numberOfTrialFrequencies = 1 + (int) ((highestFrequency - lowestFrequency) / stepOfFrequency);
    }

    /**
     * Class constructor
     *
     * @param inputDates
     * @param inputLowestFrequencyFactor
     * @param inputStepFrequencyFactor
     * @param inputHighestFrequency
     */
    public FrequencyGrid(final double[] inputDates, final double inputLowestFrequencyFactor,
            final double inputHighestFrequency) {

        this(inputDates, inputLowestFrequencyFactor, inputHighestFrequency, inputDates.length);
    }

    /**
     * Class constructor
     *
     * @param inputDates
     * @param inputLowestFrequencyFactor
     * @param inputStepFrequencyFactor
     * @param inputHighestFrequency
     */
    public FrequencyGrid(final double[] inputDates, final double inputLowestFrequencyFactor,
            final double inputHighestFrequency, final double inputFrequencyStepFactor) {

        /* Copy dates and sort them */
        final double[] deltaDates = new double[inputDates.length];
        System.arraycopy(inputDates, 0, deltaDates, 0, inputDates.length);
        Arrays.sort(deltaDates);

        /* The total time span and the lowest frequency */
        totalTimeSpan = deltaDates[inputDates.length - 1] - deltaDates[0];
        lowestFrequency = 1. / (inputLowestFrequencyFactor * totalTimeSpan);
        stepOfFrequency = 1. / (inputFrequencyStepFactor * totalTimeSpan);

        double previousValue = deltaDates[0];

        for (int index = 1; index < deltaDates.length; index++) {
            final double currentValue = deltaDates[index];
            deltaDates[index] = currentValue - previousValue;
            previousValue = currentValue;
        }

        double samplingStep = deltaDates[1];

        for (int index = 2; index < deltaDates.length; index++) {
            samplingStep = UsefulFunctions.computeGCD(samplingStep, deltaDates[index]);
        }

        nyquistFrequency = 0.5 / samplingStep;

        if (nyquistFrequency > inputHighestFrequency) {
            highestFrequency = inputHighestFrequency;
        } else {
            highestFrequency = nyquistFrequency;
        }

        numberOfTrialFrequencies = 1 + (int) ((highestFrequency - lowestFrequency) / stepOfFrequency);
    }

    /**
     * Get the highest frequency.
     *
     * @return highestFrequency : the highest frequency.
     */
    public double getHighestFrequency() {
        return highestFrequency;
    }

    /**
     * Get the lowest frequency.
     *
     * @return lowestFrequency : the lowest frequency.
     */
    public double getLowestFrequency() {
        return lowestFrequency;
    }

    /**
     * Get the total number of trial frequencies.
     *
     * @return numberOfTrialFrequencies : the total number of trial frequencies.
     */
    public int getNumberOfTrialFrequencies() {
        return numberOfTrialFrequencies;
    }

    /**
     * Get the Nyquist frequency.
     *
     * @return nyquistFrequency : the Nyquist frequency.
     */
    public double getNyquistFrequency() {
        return nyquistFrequency;
    }

    /**
     * Get the step frequency.
     *
     * @return stepOfFrequency : the step frequency.
     */
    public double getStepOfFrequency() {
        return stepOfFrequency;
    }

    /**
     * Get the total time span.
     *
     * @return totalTimeSpan : the total time span.
     */
    public double getTotalTimeSpan() {
        return totalTimeSpan;
    }

    /**
     * Get the trial frequencies
     *
     * @return frequencies : the trial frequencies
     */
    public double[] getTrialFrequencies() {

        final double[] frequencies = new double[numberOfTrialFrequencies];

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            frequencies[indexOfFrequency] = lowestFrequency + indexOfFrequency * stepOfFrequency;
        }

        return frequencies;
    }
}
