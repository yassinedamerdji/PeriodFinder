package periodfinder.module.containers;

/**
 * Class to store cosin and sinus of an angle
 *
 * @author Y. Damerdji
 *
 */
public final class TrigonometricNumber {

    /**
     * Allocate array of TrigonometricNumber
     *
     * @param theArray = TrigonometricNumber[] : The array of TrigonometricNumber
     */
    public static TrigonometricNumber[] allocateArray(final int lengthOfArray) {

        final TrigonometricNumber[] theArray = new TrigonometricNumber[lengthOfArray];

        for (int index = 0; index < lengthOfArray; index++) {
            theArray[index] = new TrigonometricNumber();
        }

        return theArray;
    }

    /** The cosinus */
    private double cosin;

    /** The sinus */
    private double sinus;

    /**
     * Class constructor
     */
    public TrigonometricNumber() {

        cosin = Double.NaN;
        sinus = Double.NaN;
    }

    /**
     * Class constructor
     *
     * @param theAngle = double : the angle
     */
    public TrigonometricNumber(final double theAngle) {

        cosin = Math.cos(theAngle);
        sinus = Math.sin(theAngle);
    }

    /**
     * Copy an other number in the current number
     *
     * @param anotherTrigonometricNumber = TrigonometricNumber : An other number
     */
    public void copy(final TrigonometricNumber anotherTrigonometricNumber) {

        cosin = anotherTrigonometricNumber.cosin;
        sinus = anotherTrigonometricNumber.sinus;
    }

    /**
     * Get the cosinus
     *
     * @return cosin = double : The cosinus
     */
    public double getCosin() {
        return cosin;
    }

    /**
     * Get the sinus
     *
     * @return sinus = double : The sinus
     */
    public double getSinus() {
        return sinus;
    }

    /**
     * Set the angle
     *
     * @param theAngle = double : the angle
     */
    public void setAngle(final double theAngle) {

        cosin = Math.cos(theAngle);
        sinus = Math.sin(theAngle);
    }

    /**
     * Set the cosinus
     *
     * @param theCos : The cosinus
     */
    public void setCosin(final double theCos) {
        cosin = theCos;
    }

    /**
     * Set the sine
     *
     * @param theSin : The sine
     */
    public void setSinus(final double theSin) {
        sinus = theSin;
    }
}
