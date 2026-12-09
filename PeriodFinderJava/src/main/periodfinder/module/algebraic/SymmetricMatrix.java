package periodfinder.module.algebraic;

/**
 * This class is used to invert symmetric matrix with different subclasses
 * following the size of the matrix
 *
 * @author Y. Damerdji
 */
public final class SymmetricMatrix {

    // We replace the logger by System.out.println
    // private static final Logger LOGGER =
    // LogManager.getLogger(SymmetricMatrix.class);

    /** the data array */
    protected final double[][] data;

    /** the dimension */
    private final int dimension;

    /**
     * Class constructor
     *
     * @param inputDimension = int : the matrix dimension
     */
    public SymmetricMatrix(final int inputDimension) {

        dimension = inputDimension;
        data = new double[dimension][];
        int i = 0;
        int iPlusOne;

        while (i < dimension) {
            iPlusOne = i + 1;
            data[i] = new double[iPlusOne];
            i = iPlusOne;
        }
    }

    /**
     * Set an element of the matrix
     *
     * @param indexOfRow    : the index of row
     * @param indexOfColumn : the index of column
     * @param theValue      : the value
     */
    public void add(final int indexOfRow, final int indexOfColumn, final double theValue) {

        data[indexOfRow][indexOfColumn] += theValue;
    }

    /**
     * Copy the input matrix here
     *
     * @param anOtherMatrix : the input matrix
     */
    public void copy(final SymmetricMatrix anOtherMatrix) {

        copy(anOtherMatrix, 0, dimension - 1);
    }

    /**
     * Copy the input matrix here
     *
     * @param anOtherMatrix : the input matrix
     */
    public void copy(final SymmetricMatrix anOtherMatrix, final int indexFirstRow, final int indexLastRow) {

        int i = indexFirstRow;
        int iPlusOne;

        while (i <= indexLastRow) {
            iPlusOne = i + 1;
            System.arraycopy(anOtherMatrix.data[i], 0, data[i], 0, iPlusOne);
            i = iPlusOne;
        }
    }

    /**
     * We need this method to reconvert the matrix to a square form for eigenvalue
     * decomposition
     *
     * @param squareMatrix : the square form of data in realMatrix shape
     */
    public void copyToSquare(final double[][] squareMatrix) {

        /*
         * squareMatrix maybe smaller than the dimension, loop to the input matrix
         * dimension
         */
        for (int iRow = 0; iRow < squareMatrix.length; iRow++) {

            for (int iColumn = 0; iColumn <= iRow; iColumn++) {

                squareMatrix[iRow][iColumn] = data[iRow][iColumn];
                squareMatrix[iColumn][iRow] = data[iRow][iColumn];
            }
        }
    }

    /**
     * Get an element of the matrix
     *
     * @param indexOfDiagonal : the index of diagonal (row and columns)
     *
     * @return the (indexOfDiagonal,indexOfDiagonal) element of the matrix
     */
    public double get(final int indexOfDiagonal) {

        return data[indexOfDiagonal][indexOfDiagonal];
    }

    /**
     * Get an element of the matrix
     *
     * @param indexOfRow    : the index of row
     * @param indexOfColumn : the index of column
     *
     * @return the (indexOfRow,indexOfColumn) element of the matrix
     */
    public double get(final int indexOfRow, final int indexOfColumn) {

        return data[indexOfRow][indexOfColumn];
    }

    /**
     * Get the absolute maximum value of the matrix
     *
     * @return the absolute maximum value of the matrix
     */
    public double getMaxAbsValue() {

        double maxAbsValue = Math.abs(data[0][0]);

        int i = 1;
        int iPlusOne;
        double absValue;

        while (i < dimension) {
            iPlusOne = i + 1;
            for (int j = 0; j < iPlusOne; j++) {
                absValue = Math.abs(data[i][j]);
                if (maxAbsValue < absValue) {
                    maxAbsValue = absValue;
                }
            }
            i = iPlusOne;
        }

        return maxAbsValue;
    }

    /**
     * Get the sub-matrix
     *
     * @param inputDimension : the input dimension. If larger than the current
     *                       dimension, we log an error and we return a null object
     *
     * @return subMatrix : the sub-matrix
     */
    public final SymmetricMatrix getSubMatrix(final int inputDimension) {

        if (inputDimension > dimension) {
            /* We prefer not throwing exceptions here */
            System.out.println("The asked dimension is larger than the maximum dimension, return a null matrix");
            return null;
        }

        final SymmetricMatrix subMatrix = new SymmetricMatrix(inputDimension);

        for (int iRow = 0; iRow < inputDimension; iRow++) {
            System.arraycopy(data[iRow], 0, subMatrix.data[iRow], 0, data[iRow].length);
        }

        return subMatrix;
    }

    /**
     * Multiply this matrix by secondSide
     *
     * @param secondSide : the array we multiply with *
     * @param result     : the resulting array
     */
    public void multiply(final double[] secondSide, final double[] result) {

        for (int iRow = 0; iRow < dimension; iRow++) {

            result[iRow] = 0;

            for (int iColumn = 0; iColumn < iRow; iColumn++) {

                result[iRow] += data[iRow][iColumn] * secondSide[iColumn];
            }

            for (int iColumn = iRow; iColumn < dimension; iColumn++) {

                result[iRow] += data[iColumn][iRow] * secondSide[iColumn];
            }
        }
    }

    /**
     * Reset to zeros
     */
    public void reset() {

        int i = 0;
        int iPlusOne;

        while (i < dimension) {
            iPlusOne = i + 1;
            for (int j = 0; j < iPlusOne; j++) {
                data[i][j] = 0.;
            }
            i = iPlusOne;
        }
    }

    /**
     * Multiply the whole matrix by a scalar
     *
     * @param theScale : the scale factor
     */
    public void scale(final double theScale) {

        for (int iRow = 0; iRow < dimension; iRow++) {

            for (int iColumn = 0; iColumn <= iRow; iColumn++) {

                data[iRow][iColumn] *= theScale;
            }
        }
    }

    /**
     * Set a diagonal element of the matrix
     *
     * @param indexOfDiagonal : the index of diagonal (row and columns)
     * @param theValue        : the value
     */
    public void set(final int indexOfDiagonal, final double theValue) {

        data[indexOfDiagonal][indexOfDiagonal] = theValue;
    }

    /**
     * Set an element of the matrix
     *
     * @param indexOfRow    : the index of row
     * @param indexOfColumn : the index of column
     * @param theValue      : the value
     */
    public void set(final int indexOfRow, final int indexOfColumn, final double theValue) {

        data[indexOfRow][indexOfColumn] = theValue;
    }

    /**
     * Get the dimension of the matrix
     *
     * @return dimension : the dimension of the matrix
     */
    public int size() {

        return dimension;
    }
}
