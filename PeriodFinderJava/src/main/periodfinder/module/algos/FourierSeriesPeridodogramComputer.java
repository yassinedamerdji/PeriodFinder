package periodfinder.module.algos;

import java.util.Arrays;

import org.apache.commons.numbers.gamma.Erf;

import periodfinder.module.algebraic.IncrementalCholeskyDecomposition;
import periodfinder.module.algebraic.SymmetricMatrix;
import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the least square periodogram following :
 *
 * Heck, A.; Manfroid, J.; Mersch, G., 1985A%26AS...59...63H.
 *
 * Reinvented by Zechmeister and Kurster 2009A%26A...496..577Z.
 *
 * @author Y. Damerdji
 */
abstract class FourierSeriesPeridodogramComputer extends PeriodogramComputer {

    /** 3-sigma probability */
    protected static final double PROBABILITY_THRESHOLD = Erf.value(3. / Math.sqrt(2.));

    /** The index of cosine */
    protected static final int INDEX_COS1 = 0;

    /** The index of sine */
    protected static final int INDEX_SIN1 = 1;

    /** The index of cosine2 */
    protected static final int INDEX_COS2 = 2;

    /** The index of sine2 */
    protected static final int INDEX_SIN2 = 3;

    /**
     * Compute the covariance of two arrays.
     *
     * @param array1 : the first array.
     * @param array2 : the second array.
     * @param mean1  : the mean of the first array.
     * @param mean2  : the mean of the second array.
     *
     * @return covariance : the covariance of array1 and array2.
     */
    protected static final double computeCovarianceUnitWeight(final double[] array1,
            final double[] meanSubtractedArray2, final double mean1) {

        double covariance = 0.;

        for (int iMes = 0; iMes < array1.length; iMes++) {

            covariance += (array1[iMes] - mean1) * meanSubtractedArray2[iMes];
        }

        return covariance / array1.length;
    }

    /**
     * Compute the covariance of two arrays.
     *
     * @param array1 : the first array.
     * @param array2 : the second array.
     * @param mean1  : the mean of the first array.
     * @param mean2  : the mean of the second array.
     *
     * @return covariance : the covariance of array1 and array2.
     */
    protected static final double computeCovarianceUnitWeight(final double[] array1, final double[] array2,
            final double mean1, final double mean2) {

        double covariance = 0.;

        for (int iMes = 0; iMes < array1.length; iMes++) {

            covariance += (array1[iMes] - mean1) * (array2[iMes] - mean2);
        }

        return covariance / array1.length;
    }

    /**
     * Compute the covariance of two arrays.
     *
     * @param array1 : the first array.
     * @param array2 : the second array.
     * @param mean1  : the mean of the first array.
     * @param mean2  : the mean of the second array.
     *
     * @return covariance : the covariance of array1 and array2.
     */
    protected static final double computeCovarianceWeighted(final double[] normalizedWeights, final double[] array1,
            final double[] meanSubtractedArray2, final double mean1) {

        double covariance = 0.;

        for (int iMes = 0; iMes < normalizedWeights.length; iMes++) {

            covariance += normalizedWeights[iMes] * (array1[iMes] - mean1) * meanSubtractedArray2[iMes];
        }

        return covariance;
    }

    /**
     * Compute the covariance of two arrays.
     *
     * @param array1 : the first array.
     * @param array2 : the second array.
     * @param mean1  : the mean of the first array.
     * @param mean2  : the mean of the second array.
     *
     * @return covariance : the covariance of array1 and array2.
     */
    protected static final double computeCovarianceWeighted(final double[] normalizedWeights, final double[] array1,
            final double[] array2, final double mean1, final double mean2) {

        double covariance = 0.;

        for (int iMes = 0; iMes < normalizedWeights.length; iMes++) {

            covariance += normalizedWeights[iMes] * (array1[iMes] - mean1) * (array2[iMes] - mean2);
        }

        return covariance;
    }

    /** The Jacobian matrix */
    private final double[][] jacobianMatrix;

    /** The mean of Jacobian matrix columns */
    private final double[] meanJacobianMatrixColumns;

    /** The Jacobian matrix times the observations */
    private final double[] secondSideArray;

    /** The fit coefficients */
    private final double[] fitCoefficients;

    /** The curvature matrix */
    private final SymmetricMatrix curvatureMatrix;

    private final IncrementalCholeskyDecomposition theCholeskyDecomposition;

    /** cos(2 pi \Delta f t) and sin(2 pi \Delta f t) */
    private final double[][] cosSinDeltaPhases;

    /** The length of the Fourier series expansion */
    protected final int fourierSeriesLength;

    /** The effective length of the Fourier series expansion */
    protected int effectiveFourierSeriesLength;

    /** The ratio of Degree ofFreedom */
    protected final double ratioOfDoF;

    /**
     * We use optimization formula to compute cos(phase) and sin(phase). This number
     * indicates the number of loops with optimized sinus and cosinus.
     */
    private final int resetCosinSineEvery;

    /**
     * The number of cycles where we update cosine and sine using trigonometric
     * methods
     */
    private final int numberOfFullCycles;

    /** The number of ietrations in the last cycle. */
    private final int numberOfRemainingCycles;

    /** The variance of observations */
    protected double varianceOfObservations;

    /** The variance of gaussian noises */
    protected double[] varianceOfNoises;

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : The observation dates.
     * @param inputStartFrequency           : The start frequency in the grid of
     *                                      trial frequencies.
     * @param inputStepFrequency            : The step frequency in the grid of
     *                                      trial frequencies.
     * @param inputIndexStartFrequency      : The index of start frequency for the
     *                                      current thread in the grid of trial
     *                                      frequencies.
     * @param inputNumberOfTrialFrequencies : The number of trial frequencies for
     *                                      this thread.
     * @param doubleHarmonic                : fundamental or fundamental plus first
     *                                      harmonic.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     */
    protected FourierSeriesPeridodogramComputer(final int inputFourierSeriesLength,
            final double[] inputObservationDates, final double inputLowestFrequency, final double inputStepFrequency,
            final int inputNumberOfShiftFrequencies, final int inputNumberOfTrialFrequencies,
            final int inputResetCosinSineEvery) {

        super(inputObservationDates, inputLowestFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);

        fourierSeriesLength = inputFourierSeriesLength;
        resetCosinSineEvery = inputResetCosinSineEvery;

        final int numberOfTerms = 2 * fourierSeriesLength;
        jacobianMatrix = new double[numberOfTerms][numberOfObservations];
        meanJacobianMatrixColumns = new double[numberOfTerms];
        secondSideArray = new double[numberOfTerms];
        fitCoefficients = new double[numberOfTerms];
        curvatureMatrix = new SymmetricMatrix(numberOfTerms);
        cosSinDeltaPhases = new double[2][numberOfObservations];
        theCholeskyDecomposition = new IncrementalCholeskyDecomposition(numberOfTerms);
        ratioOfDoF = (numberOfObservations - 2. * fourierSeriesLength - 1) / (2. * fourierSeriesLength);
        numberOfFullCycles = numberOfTrialFrequencies / resetCosinSineEvery;
        numberOfRemainingCycles = numberOfTrialFrequencies - numberOfFullCycles * resetCosinSineEvery;

        computeTrigonometricSteps();
    }

    /**
     * Compute the periodogram value of the noise realizations.
     *
     * @param indexOfRealization : The index of gaussian noise realization.
     *
     * @return the periodogram value of the noise realizations.
     */
    @Override
    protected double computeNoisePeriodogramValue(final int indexOfRealization) {
        return computePeriodogramValue(gaussianRandomNumbers[indexOfRealization], varianceOfNoises[indexOfRealization]);
    }

    /**
     * Compute the periodogram value of the observations.
     *
     * @return the periodogram value of the observations.
     */
    @Override
    protected double computeObservationPeriodogramValue() {

        return computePeriodogramValue(theObservations, varianceOfObservations);
    }

    /**
     * Compute the peridogram value
     *
     * @param meanSubtractedObservations : The mean subtracted observations
     * @param theVariance                : The variance
     *
     * @return The peridogram value
     */
    protected abstract double computePeriodogramValue(final double[] meanSubtractedObservations,
            final double theVariance);

    protected abstract void computeSecondSide(final double[] meanSubtractedObservations, final int iRow);

    protected final void computeSecondSideUnitWeight(final double[] meanSubtractedObservations, final int iRow) {
        secondSideArray[iRow] = computeCovarianceUnitWeight(jacobianMatrix[iRow], meanSubtractedObservations,
                meanJacobianMatrixColumns[iRow]);
    }

    protected final void computeSecondSideWeighted(final double[] normalizedWeights,
            final double[] meanSubtractedObservations, final int iRow) {
        secondSideArray[iRow] = computeCovarianceWeighted(normalizedWeights, jacobianMatrix[iRow],
                meanSubtractedObservations, meanJacobianMatrixColumns[iRow]);
    }

    /**
     * Compute the cos(phases), sin(phases)
     *
     * @param frequency : the input frequency
     */
    protected abstract void computeTrigonometricNumbers(final double frequency);

    /**
     * Compute the cos(phases), sin(phases)
     *
     * @param frequency : the input frequency
     */
    protected final void computeTrigonometricNumbersUnitWeight(final double frequency) {

        meanJacobianMatrixColumns[INDEX_COS1] = 0.;
        meanJacobianMatrixColumns[INDEX_SIN1] = 0.;

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeUnnormalisedPhaseWithFrequency(observationDates[iMes],
                    frequency);
            jacobianMatrix[INDEX_COS1][iMes] = Math.cos(phase);
            jacobianMatrix[INDEX_SIN1][iMes] = Math.sin(phase);

            meanJacobianMatrixColumns[INDEX_COS1] += jacobianMatrix[INDEX_COS1][iMes];
            meanJacobianMatrixColumns[INDEX_SIN1] += jacobianMatrix[INDEX_SIN1][iMes];
        }

        meanJacobianMatrixColumns[INDEX_COS1] /= numberOfObservations;
        meanJacobianMatrixColumns[INDEX_SIN1] /= numberOfObservations;
    }

    /**
     * Compute the cos(phases), sin(phases)
     *
     * @param frequency : the input frequency
     */
    protected final void computeTrigonometricNumbersWeighted(final double frequency, final double[] normalizedWeights) {

        meanJacobianMatrixColumns[INDEX_COS1] = 0.;
        meanJacobianMatrixColumns[INDEX_SIN1] = 0.;

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeUnnormalisedPhaseWithFrequency(observationDates[iMes],
                    frequency);
            jacobianMatrix[INDEX_COS1][iMes] = Math.cos(phase);
            jacobianMatrix[INDEX_SIN1][iMes] = Math.sin(phase);

            meanJacobianMatrixColumns[INDEX_COS1] += normalizedWeights[iMes] * jacobianMatrix[INDEX_COS1][iMes];
            meanJacobianMatrixColumns[INDEX_SIN1] += normalizedWeights[iMes] * jacobianMatrix[INDEX_SIN1][iMes];
        }
    }

    /**
     * Intialize the cos(deltaPhases), sin(deltaPhases)
     */
    private void computeTrigonometricSteps() {

        for (int index = 0; index < numberOfObservations; index++) {

            final double deltaPhase = UsefulFunctions.computeUnnormalisedPhaseWithFrequency(observationDates[index],
                    stepFrequency);
            cosSinDeltaPhases[INDEX_COS1][index] = Math.cos(deltaPhase);
            cosSinDeltaPhases[INDEX_SIN1][index] = Math.sin(deltaPhase);
        }
    }

    /**
     * Compute the curvature matrix and its Cholesky decomposition
     */
    protected abstract void decomposeAlgebraicSystem();

    /**
     * Fill the Curvature matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected abstract boolean fillAndDecomposeCurvatureMatrix(final int iHarStart, final int iHarEnd);

    /**
     * Fill the Curvature matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected final boolean fillAndDecomposeCurvatureMatrixUnitWeight(final int iHarStart, final int iHarEnd) {

        final int iRowStart = 2 * (iHarStart - 1);
        final int iRowEnd = 2 * iHarEnd - 1;

        for (int iRow = iRowStart; iRow <= iRowEnd; iRow++) {

            for (int iCol = 0; iCol <= iRow; iCol++) {

                final double theSum = computeCovarianceUnitWeight(jacobianMatrix[iRow], jacobianMatrix[iCol],
                        meanJacobianMatrixColumns[iRow], meanJacobianMatrixColumns[iCol]);

                curvatureMatrix.set(iRow, iCol, theSum);
            }
        }

        return theCholeskyDecomposition.decompose(curvatureMatrix, iRowStart, iRowEnd);
    }

    /**
     * Fill the Curvature matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected final boolean fillAndDecomposeCurvatureMatrixWeighted(final int iHarStart, final int iHarEnd,
            final double[] normalizedWeights) {

        final int iRowStart = 2 * (iHarStart - 1);
        final int iRowEnd = 2 * iHarEnd - 1;

        for (int iRow = iRowStart; iRow <= iRowEnd; iRow++) {

            for (int iCol = 0; iCol <= iRow; iCol++) {

                final double theSum = computeCovarianceWeighted(normalizedWeights, jacobianMatrix[iRow],
                        jacobianMatrix[iCol], meanJacobianMatrixColumns[iRow], meanJacobianMatrixColumns[iCol]);

                curvatureMatrix.set(iRow, iCol, theSum);
            }
        }

        return theCholeskyDecomposition.decompose(curvatureMatrix, iRowStart, iRowEnd);
    }

    /**
     * Fill the Jacobian matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected abstract void fillJacobianMatrix(final int iHarStart, final int iHarEnd);

    /**
     * Fill the Jacobian matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected final void fillJacobianMatrixUnitWeight(final int iHarStart, final int iHarEnd) {

        int indexCosMinusTwo = 2 * (iHarStart - 1);
        int indexSinMinusTwo = indexCosMinusTwo + 1;
        final int lastIndex = 2 * (iHarEnd - 1);

        while (indexSinMinusTwo < lastIndex) {

            final int indexCos = indexSinMinusTwo + 1;
            final int indexSin = indexCos + 1;

            meanJacobianMatrixColumns[indexCos] = 0.;
            meanJacobianMatrixColumns[indexSin] = 0.;

            for (int iMes = 0; iMes < numberOfObservations; iMes++) {
                jacobianMatrix[indexCos][iMes] = jacobianMatrix[INDEX_COS1][iMes]
                        * jacobianMatrix[indexCosMinusTwo][iMes]
                        - jacobianMatrix[INDEX_SIN1][iMes] * jacobianMatrix[indexSinMinusTwo][iMes];
                jacobianMatrix[indexSin][iMes] = jacobianMatrix[INDEX_COS1][iMes]
                        * jacobianMatrix[indexSinMinusTwo][iMes]
                        + jacobianMatrix[INDEX_SIN1][iMes] * jacobianMatrix[indexCosMinusTwo][iMes];

                meanJacobianMatrixColumns[indexCos] += jacobianMatrix[indexCos][iMes];
                meanJacobianMatrixColumns[indexSin] += jacobianMatrix[indexSin][iMes];
            }

            meanJacobianMatrixColumns[indexCos] /= numberOfObservations;
            meanJacobianMatrixColumns[indexSin] /= numberOfObservations;

            indexCosMinusTwo = indexCos;
            indexSinMinusTwo = indexSin;
        }
    }

    /**
     * Fill the Jacobian matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    protected final void fillJacobianMatrixWeighted(final int iHarStart, final int iHarEnd,
            final double[] normalizedWeights) {

        int indexCosMinusTwo = 2 * (iHarStart - 1);
        int indexSinMinusTwo = indexCosMinusTwo + 1;
        final int lastIndex = 2 * (iHarEnd - 1);

        while (indexSinMinusTwo < lastIndex) {

            final int indexCos = indexSinMinusTwo + 1;
            final int indexSin = indexCos + 1;

            meanJacobianMatrixColumns[indexCos] = 0.;
            meanJacobianMatrixColumns[indexSin] = 0.;

            for (int iMes = 0; iMes < numberOfObservations; iMes++) {
                jacobianMatrix[indexCos][iMes] = jacobianMatrix[INDEX_COS1][iMes]
                        * jacobianMatrix[indexCosMinusTwo][iMes]
                        - jacobianMatrix[INDEX_SIN1][iMes] * jacobianMatrix[indexSinMinusTwo][iMes];
                jacobianMatrix[indexSin][iMes] = jacobianMatrix[INDEX_COS1][iMes]
                        * jacobianMatrix[indexSinMinusTwo][iMes]
                        + jacobianMatrix[INDEX_SIN1][iMes] * jacobianMatrix[indexCosMinusTwo][iMes];

                meanJacobianMatrixColumns[indexCos] += normalizedWeights[iMes] * jacobianMatrix[indexCos][iMes];
                meanJacobianMatrixColumns[indexSin] += normalizedWeights[iMes] * jacobianMatrix[indexSin][iMes];
            }

            indexCosMinusTwo = indexCos;
            indexSinMinusTwo = indexSin;
        }
    }

    /**
     * Finalize the periodogram computation.
     *
     * @param iRowEnd : the last row.
     *
     * @return spectrumValue : the periodogram value
     */
    protected final double finalizePeridogramComputation(final int iRowEnd) {

        double spectrumValue = 0.;

        for (int iRow = 0; iRow <= iRowEnd; iRow++) {
            spectrumValue += secondSideArray[iRow] * fitCoefficients[iRow];
        }

        return spectrumValue;
    }

    /**
     * Get a coefficient.
     *
     * @param indexOfCoef : the index of the wanted coefficient.
     *
     * @return the coefficient.
     */
    protected final double getCoefficient(final int indexOfCoef) {

        return fitCoefficients[indexOfCoef];
    }

    private void incrementTrigonometry(final int iMes) {

        final double copyCos = jacobianMatrix[0][iMes];
        final double copySin = jacobianMatrix[1][iMes];
        jacobianMatrix[INDEX_COS1][iMes] = copyCos * cosSinDeltaPhases[INDEX_COS1][iMes]
                - copySin * cosSinDeltaPhases[INDEX_SIN1][iMes];
        jacobianMatrix[INDEX_SIN1][iMes] = copyCos * cosSinDeltaPhases[INDEX_SIN1][iMes]
                + copySin * cosSinDeltaPhases[INDEX_COS1][iMes];

        /* Saturate */
        if (jacobianMatrix[INDEX_COS1][iMes] > 1.0) {
            jacobianMatrix[INDEX_COS1][iMes] = 1.0;
            jacobianMatrix[INDEX_SIN1][iMes] = 0.;
        } else if (jacobianMatrix[INDEX_COS1][iMes] < -1.0) {
            jacobianMatrix[INDEX_COS1][iMes] = -1.0;
            jacobianMatrix[INDEX_SIN1][iMes] = 0.;
        }

        if (jacobianMatrix[INDEX_SIN1][iMes] > 1.0) {
            jacobianMatrix[INDEX_SIN1][iMes] = 1.0;
            jacobianMatrix[INDEX_COS1][iMes] = 0.;
        } else if (jacobianMatrix[INDEX_SIN1][iMes] < -1.0) {
            jacobianMatrix[INDEX_SIN1][iMes] = -1.0;
            jacobianMatrix[INDEX_COS1][iMes] = 0.;
        }
    }

    /**
     * Loop over frequencies to compute the periodogram.
     */
    @Override
    protected void loopFrequenciesPeridogram() {

        int indexOfFrequency = 0;

        for (int indexCycle = 0; indexCycle < numberOfFullCycles; indexCycle++) {

            final double startLoopFrequency = lowestFrequency
                    + (indexCycle * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
            computeTrigonometricNumbers(startLoopFrequency);

            for (int indexRepet = 0; indexRepet < resetCosinSineEvery; indexRepet++) {

                currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

                theCholeskyDecomposition.reset();

                /* Compute the curvature matrix and its decomposition */
                decomposeAlgebraicSystem();

                if (effectiveFourierSeriesLength > 0) {
                    /* Compute the peridogram */
                    periodogram[indexOfFrequency] = computeObservationPeriodogramValue();
                }

                /* Update trigonometric numbers */
                updateTrigonometricNumbers();
                indexOfFrequency++;
            }
        }

        final double startLoopFrequency = lowestFrequency
                + (numberOfFullCycles * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
        computeTrigonometricNumbers(startLoopFrequency);

        for (int indexRepet = 0; indexRepet < numberOfRemainingCycles; indexRepet++) {

            currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

            theCholeskyDecomposition.reset();

            /* Compute the curvature matrix and its decomposition */
            decomposeAlgebraicSystem();

            if (effectiveFourierSeriesLength > 0) {
                /* Compute the peridogram */
                periodogram[indexOfFrequency] = computeObservationPeriodogramValue();
            }

            /* Update trigonometric numbers */
            updateTrigonometricNumbers();
            indexOfFrequency++;
        }
    }

    /**
     * Loop over frequencies to compute the periodogram.
     */
    @Override
    protected void loopFrequenciesShuffleECDF() {

        Arrays.fill(theECDF, 0.);

        /* Create a copy of the observation */
        final double[] copyOfObservations = new double[theObservations.length];
        System.arraycopy(theObservations, 0, copyOfObservations, 0, theObservations.length);

        for (int indexCycle = 0; indexCycle < numberOfFullCycles; indexCycle++) {

            final double startLoopFrequency = lowestFrequency
                    + (indexCycle * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
            computeTrigonometricNumbers(startLoopFrequency);

            for (int indexRepet = 0; indexRepet < resetCosinSineEvery; indexRepet++) {

                currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

                theCholeskyDecomposition.reset();

                /* Compute the curvature matrix and its decomposition */
                decomposeAlgebraicSystem();

                if (effectiveFourierSeriesLength > 0) {

                    /* Loop over shuffling steps */
                    int iMC = 0;
                    while (iMC < numberOfMonteCarloRealizations) {

                        final int iMCPlusOne = iMC + 1;
                        final int numberOfCopied = theObservations.length - iMCPlusOne;

                        /* Do a complete rotation of the observations */
                        System.arraycopy(copyOfObservations, iMCPlusOne, theObservations, 0, numberOfCopied);
                        System.arraycopy(copyOfObservations, 0, theObservations, numberOfCopied, iMCPlusOne);

                        final double theDistance = computeObservationPeriodogramValue();

                        if (theECDF[iMC] < theDistance) {
                            theECDF[iMC] = theDistance;
                        }

                        iMC = iMCPlusOne;
                    }
                }

                /* Update trigonometric numbers */
                updateTrigonometricNumbers();
            }
        }

        final double startLoopFrequency = lowestFrequency
                + (numberOfFullCycles * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
        computeTrigonometricNumbers(startLoopFrequency);

        for (int indexRepet = 0; indexRepet < numberOfRemainingCycles; indexRepet++) {

            currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

            theCholeskyDecomposition.reset();

            /* Compute the curvature matrix and its decomposition */
            decomposeAlgebraicSystem();

            if (effectiveFourierSeriesLength > 0) {

                /* Loop over shuffling steps */
                int iMC = 0;
                while (iMC < numberOfMonteCarloRealizations) {

                    final int iMCPlusOne = iMC + 1;
                    final int numberOfCopied = theObservations.length - iMCPlusOne;

                    /* Do a complete rotation of the observations */
                    System.arraycopy(copyOfObservations, iMCPlusOne, theObservations, 0, numberOfCopied);
                    System.arraycopy(copyOfObservations, 0, theObservations, numberOfCopied, iMCPlusOne);

                    final double theDistance = computeObservationPeriodogramValue();

                    if (theECDF[iMC] < theDistance) {
                        theECDF[iMC] = theDistance;
                    }

                    iMC = iMCPlusOne;
                }
            }

            /* Update trigonometric numbers */
            updateTrigonometricNumbers();
        }

        /* Reset the observations to their original state */
        System.arraycopy(copyOfObservations, 0, theObservations, 0, theObservations.length);
    }

    /**
     * Loop over frequencies to compute the ECDF.
     */
    @Override
    protected void loopFrequenciesWhiteNoiseECDF() {

        Arrays.fill(theECDF, 0.);

        for (int indexCycle = 0; indexCycle < numberOfFullCycles; indexCycle++) {

            final double startLoopFrequency = lowestFrequency
                    + (indexCycle * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
            computeTrigonometricNumbers(startLoopFrequency);

            for (int indexRepet = 0; indexRepet < resetCosinSineEvery; indexRepet++) {

                currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

                theCholeskyDecomposition.reset();

                /* Compute the curvature matrix and its decomposition */
                decomposeAlgebraicSystem();

                if (effectiveFourierSeriesLength > 0) {
                    /* Do Monte-Carlo */
                    makeMonteCarlo();
                }

                /* Update trigonometric numbers */
                updateTrigonometricNumbers();
            }
        }

        final double startLoopFrequency = lowestFrequency
                + (numberOfFullCycles * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
        computeTrigonometricNumbers(startLoopFrequency);

        for (int indexRepet = 0; indexRepet < numberOfRemainingCycles; indexRepet++) {

            currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

            theCholeskyDecomposition.reset();

            /* Compute the curvature matrix and its decomposition */
            decomposeAlgebraicSystem();

            if (effectiveFourierSeriesLength > 0) {
                /* Do Monte-Carlo */
                makeMonteCarlo();
            }

            /* Update trigonometric numbers */
            updateTrigonometricNumbers();
        }
    }

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    @Override
    protected void makeMonteCarlo() {

        /* Loop over Monte-Carlo realizations */
        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {

            final double fisher = computeNoisePeriodogramValue(iMC);

            if (theECDF[iMC] < fisher) {
                theECDF[iMC] = fisher;
            }
        }
    }

    protected final void solveByCholeskyDecomposition(final int iRowStart, final int iRowEnd) {
        theCholeskyDecomposition.solveSystem(secondSideArray, fitCoefficients, iRowStart, iRowEnd);
    }

    /**
     * Increase the sinus(phases) and cosin(phases) arrays To avoid computing cos
     * and sin trigonometric function we use the properties : cos(a + b) = cos(a)
     * cos(b) - sin(a) sin(b) sin(a + b) = sin(a) cos(b) + cos(a) sin(b)
     */
    protected abstract void updateTrigonometricNumbers();

    /**
     * Increase the sinus(phases) and cosin(phases) arrays To avoid computing cos
     * and sin trigonometric function we use the properties : cos(a + b) = cos(a)
     * cos(b) - sin(a) sin(b) sin(a + b) = sin(a) cos(b) + cos(a) sin(b)
     */
    protected final void updateTrigonometricNumbersUnitWeight() {

        meanJacobianMatrixColumns[INDEX_COS1] = 0.;
        meanJacobianMatrixColumns[INDEX_SIN1] = 0.;

        /* recompute cosinPhases and sinusPhases */
        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            incrementTrigonometry(iMes);

            meanJacobianMatrixColumns[INDEX_COS1] += jacobianMatrix[INDEX_COS1][iMes];
            meanJacobianMatrixColumns[INDEX_SIN1] += jacobianMatrix[INDEX_SIN1][iMes];
        }

        meanJacobianMatrixColumns[INDEX_COS1] /= numberOfObservations;
        meanJacobianMatrixColumns[INDEX_SIN1] /= numberOfObservations;
    }

    /**
     * Increase the sinus(phases) and cosin(phases) arrays To avoid computing cos
     * and sin trigonometric function we use the properties : cos(a + b) = cos(a)
     * cos(b) - sin(a) sin(b) sin(a + b) = sin(a) cos(b) + cos(a) sin(b)
     */
    protected final void updateTrigonometricNumbersWeighted(final double[] normalizedWeights) {

        meanJacobianMatrixColumns[INDEX_COS1] = 0.;
        meanJacobianMatrixColumns[INDEX_SIN1] = 0.;

        /* recompute cosinPhases and sinusPhases */
        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            incrementTrigonometry(iMes);

            meanJacobianMatrixColumns[INDEX_COS1] += normalizedWeights[iMes] * jacobianMatrix[INDEX_COS1][iMes];
            meanJacobianMatrixColumns[INDEX_SIN1] += normalizedWeights[iMes] * jacobianMatrix[INDEX_SIN1][iMes];
        }
    }
}
