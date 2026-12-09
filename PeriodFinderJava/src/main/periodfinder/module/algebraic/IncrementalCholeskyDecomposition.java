package periodfinder.module.algebraic;

import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import java.util.Arrays;

/**
 * This class is used to make the Cholesky decomposition of the curvature matrix
 * used in the different algebraic systems in this package.
 *
 * @author Y. Damerdji
 */
public final class IncrementalCholeskyDecomposition {

    /** The Cholesky decomposition of the curvature matrix. */
    private final SymmetricMatrix matrixL;

    /**
     * Due to Jacobi pre-conditionning, we need a working copy of the input matrix.
     */
    private final SymmetricMatrix workingCopy;

    /** L * L' * X = B => L Y = B where Y = L' * X (intermediateArray is Y). */
    private final double[] intermediateArray;

    /**
     * The dimension of the matrix
     */
    private final int matrixDimension;

    /**
     * The dimension of the matrix
     */
    private final int matrixDimensionMinusOne;

    private final double[] sqrtOfDiagonal;

    /**
     * Class constructor.
     *
     * @param theMatrixDimension : The dimension of the problem.
     */
    public IncrementalCholeskyDecomposition(final int theMatrixDimension) {

        matrixDimension = theMatrixDimension;
        matrixDimensionMinusOne = matrixDimension - 1;
        matrixL = new SymmetricMatrix(matrixDimension);
        workingCopy = new SymmetricMatrix(matrixDimension);
        intermediateArray = new double[matrixDimension];
        sqrtOfDiagonal = new double[matrixDimension];
    }

    /**
     * Check the matrix against singularity.
     *
     * @param indexLastColumn : the index of the last column to be considered.
     *
     * @return true if the matrix is singular, false otherwise.
     */
    private boolean checkSingularity(final int indexLastColumn) {

        /* Find the maximum of the diagonal of matrixL */
        double maximumOfDiagonal = matrixL.get(0);

        for (int indexOfDiagonal = 1; indexOfDiagonal < indexLastColumn; indexOfDiagonal++) {

            if (maximumOfDiagonal < matrixL.get(indexOfDiagonal)) {
                maximumOfDiagonal = matrixL.get(indexOfDiagonal);
            }
        }

        /*
         * If the maximum of the diagonal is very small, we consider that the whole
         * matrix is bad
         */
        final double lowestLimitConditionNumber = 10. * EPSILON * indexLastColumn * indexLastColumn;

        if (maximumOfDiagonal * maximumOfDiagonal < lowestLimitConditionNumber) {
            return true;
        }

        /*
         * Find the index where square(matrixL(indexOfDiagonal,indexOfDiagonal) /
         * maximumOfDiagonal) > threshold
         */
        for (int indexOfDiagonal = 0; indexOfDiagonal < indexLastColumn; indexOfDiagonal++) {

            double theRatio = matrixL.get(indexOfDiagonal) / maximumOfDiagonal;
            theRatio *= theRatio;

            if (theRatio < lowestLimitConditionNumber) {
                /* The matrix is singular */
                return true;
            }
        }

        return false;
    }

    /**
     * Decompose the curvature matrix using Cholesky decomposition.
     *
     * @param curvatureMatrix : The curvature matrix. It is a semi definite matrix
     *                        by construction.
     *
     * @return true if the matrix is singular or not definite positive matrix.
     */
    public boolean decompose(final SymmetricMatrix curvatureMatrix) {

        return decompose(curvatureMatrix, 0, matrixDimensionMinusOne);
    }

    /**
     * Decompose the curvature matrix using Cholesky decomposition.
     *
     * @param curvatureMatrix : The curvature matrix. It is a semi definite matrix
     *                        by construction.
     * @param indexOfFirstRow : The index of the first column to be considered.
     * @param indexOfLastRow  : The index of the last column to be considered.
     *
     * @return true if the matrix is singular or not definite positive matrix, false
     *         otherwise.
     *
     */
    public boolean decompose(final SymmetricMatrix curvatureMatrix, final int indexOfFirstRow,
            final int indexOfLastRow) {

        workingCopy.copy(curvatureMatrix, indexOfFirstRow, indexOfLastRow);

        // Do Jacobi pre-conditionning
        final boolean doeDiverge = doJacobiPreconditionning(indexOfFirstRow, indexOfLastRow);
        if (doeDiverge) {
            // This is not a definite positive matrix
            return true;
        }

        for (int iRow = indexOfFirstRow; iRow <= indexOfLastRow; iRow++) {

            int j = 0;
            while (j < iRow) {

                double theSum = 0.;
                int k = 0;
                while (k < j) {
                    theSum += matrixL.get(iRow, k) * matrixL.get(j, k);
                    k++;
                }

                matrixL.set(iRow, j, (workingCopy.get(iRow, j) - theSum) / matrixL.get(j));
                j++;
            }

            double theSum = 0.;
            int k = 0;
            while (k < iRow) {
                theSum += matrixL.get(iRow, k) * matrixL.get(iRow, k);
                k++;
            }
            final double theSquare = workingCopy.get(iRow) - theSum;

            if (theSquare > 0.) {

                matrixL.set(iRow, Math.sqrt(theSquare));

            } else {

                /* We can not continue the decomposition, the matrix is not definite positive */
                return true;
            }
        }

        /* Check whether the matrix is singular */
        return checkSingularity(indexOfLastRow);
    }

    /**
     * Apply Jacobi preconditionning of curvatureMatrix.
     *
     * @param curvatureMatrix : The curvature matrix. It is a semi definite matrix
     *                        by construction.
     * @param indexOfFirstRow : The index of the first column to be considered.
     * @param indexOfLastRow  : The index of the last column to be considered.
     *
     * @return true if the matrix is not definite positive matrix, false otherwise.
     *
     */
    private final boolean doJacobiPreconditionning(final int indexOfFirstRow, final int indexOfLastRow) {

        for (int iRow = indexOfFirstRow; iRow <= indexOfLastRow; iRow++) {

            if (workingCopy.get(iRow) > 0.) {

                sqrtOfDiagonal[iRow] = Math.sqrt(workingCopy.get(iRow));

                workingCopy.set(iRow, 1.);

                for (int iCol = 0; iCol < iRow; iCol++) {
                    workingCopy.set(iRow, iCol,
                            workingCopy.get(iRow, iCol) / sqrtOfDiagonal[iRow] / sqrtOfDiagonal[iCol]);
                }

            } else {

                return true;
            }
        }

        return false;
    }

    /**
     * Reset the decomposition
     */
    public void reset() {
        matrixL.reset();
        workingCopy.reset();
        Arrays.fill(sqrtOfDiagonal, 0.);
        Arrays.fill(intermediateArray, 0.);
    }

    /**
     * The algebraic system A*X = B is solved using the Cholesky decomposition : A =
     * L' * L where L is the Cholesky decomposition of the matrix A L' * L * X = B
     * => L' * Y = B with Y = L * X Y is what we call intermediateArray.
     *
     * @param projectedObservations : The second side of the algebraic system (array
     *                              B in the description above).
     * @param fitCoefficients       : The fit coefficient (solution X of the system
     *                              as described above).
     */
    public void solveSystem(final double[] projectedObservations, final double[] fitCoefficients) {

        solveSystem(projectedObservations, fitCoefficients, 0, matrixDimensionMinusOne);
    }

    /**
     * The algebraic system A*X = B is solved using the Cholesky decomposition : A =
     * L' * L where L is the Cholesky decomposition of the matrix A L' * L * X = B
     * => L' * Y = B with Y = L * X Y is what we call intermediateArray.
     *
     * @param projectedObservations : The second side of the algebraic system (array
     *                              B in the description above).
     * @param fitCoefficients       : The fit coefficient (solution X of the system
     *                              as described above).
     * @param indexOfLastColumn     : The index of the last column to be considered.
     */
    public void solveSystem(final double[] projectedObservations, final double[] fitCoefficients,
            final int indexOfLastColumn) {

        solveSystem(projectedObservations, fitCoefficients, 0, indexOfLastColumn);
    }

    /**
     * The algebraic system A*X = B is solved using the Cholesky decomposition : A =
     * L' * L where L is the Cholesky decomposition of the matrix A L' * L * X = B
     * => L' * Y = B with Y = L * X Y is what we call intermediateArray.
     *
     * @param projectedObservations : The second side of the algebraic system (array
     *                              B in the description above).
     * @param fitCoefficients       : The fit coefficient (solution X of the system
     *                              as described above).
     * @param indexOfFirstColumn    : The index of the first column to be
     *                              considered.
     * @param indexOfLastColumn     : The index of the last column to be considered.
     */
    public void solveSystem(final double[] projectedObservations, final double[] fitCoefficients,
            final int indexOfFirstColumn, final int indexOfLastColumn) {

        // Fill intermediateSolution
        for (int indexOfRow = indexOfFirstColumn; indexOfRow <= indexOfLastColumn; indexOfRow++) {

            double theSum = 0.;
            int k = 0;
            while (k < indexOfRow) {
                theSum += sqrtOfDiagonal[indexOfRow] * matrixL.get(indexOfRow, k) * intermediateArray[k];
                k++;
            }

            intermediateArray[indexOfRow] = (projectedObservations[indexOfRow] - theSum)
                    / matrixL.get(indexOfRow, indexOfRow) / sqrtOfDiagonal[indexOfRow];
        }

        for (int indexOfRow = indexOfLastColumn; indexOfRow >= 0; indexOfRow--) {
            double theSum = 0.;
            int k = indexOfLastColumn;
            while (k > indexOfRow) {
                theSum += sqrtOfDiagonal[k] * matrixL.get(k, indexOfRow) * fitCoefficients[k];
                k--;
            }
            fitCoefficients[indexOfRow] = (intermediateArray[indexOfRow] - theSum) / matrixL.get(indexOfRow, indexOfRow)
                    / sqrtOfDiagonal[indexOfRow];
        }
    }
}
