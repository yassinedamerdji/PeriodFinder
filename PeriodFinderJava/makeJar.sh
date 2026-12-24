#!/bin/bash
EXTERNAL_JARS=../jars/commons-rng-core-1.5.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-rng-simple-1.5.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-rng-sampling-1.5.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-rng-client-api-1.5.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-numbers-core-1.3.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-numbers-fraction-1.3.jar
EXTERNAL_JARS=$EXTERNAL_JARS:../jars/commons-numbers-gamma-1.3.jar

clear
rm -rf build
mkdir build
javac -Xlint:deprecation --release 11 -d build -sourcepath src/main -cp $EXTERNAL_JARS `find src/main -name *.java` && cd build && cp -r ../src/main/periodfinder . && jar cvfM ../PeriodFinderJava-1.0.jar periodfinder && cd .. && mv PeriodFinderJava-1.0.jar ../jars/ && rm -rf build
