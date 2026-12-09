function [detrendedDates, detrendedFlux, detrendedFluxErrors] = detrendFlux(dates, flux, fluxErrors, thePeriod)

medianCadence     = median(diff(dates));
expectedNumberOfObservationsPerSegment = round(thePeriod / medianCadence);

thresholdGap        = 10 * medianCadence;
detrendedDates      = nan(size(dates));
detrendedFlux       = nan(size(flux));
detrendedFluxErrors = nan(size(fluxErrors));

counterSegment    = 0;
indexStartSegment = -1;
detrendIndexStart = 1;
indexStart        = 1;
indexEndMinusOne  = indexStart;
indexEnd          = indexStart + 1;
centerDates       = zeros(size(dates));
medianFluxes      = zeros(size(dates));

while indexEnd               <= length(dates)

    diffDate                  = dates(indexEnd) - dates(indexEndMinusOne);

    if diffDate              >= thresholdGap

        % Large Gap
        if counterSegment    >= 2
            detrendIndexEnd   = detrendIndexStart + indexEndMinusOne - indexStartSegment;
            thePoly           = polyfit(centerDates(1 : counterSegment), medianFluxes(1 : counterSegment),1);
            detrendedDates(detrendIndexStart : detrendIndexEnd)      = dates(indexStartSegment : indexEndMinusOne);
            fittedLine        = polyval(thePoly,detrendedDates(detrendIndexStart : detrendIndexEnd));
            detrendedFlux(detrendIndexStart : detrendIndexEnd)       = flux(indexStartSegment : indexEndMinusOne) ./ fittedLine;
            detrendedFluxErrors(detrendIndexStart : detrendIndexEnd) = fluxErrors(indexStartSegment : indexEndMinusOne) ./ fittedLine;
            detrendIndexStart = detrendIndexEnd + 1;
        end
        % Reset the segment counters
        counterSegment        = 0;
        indexStartSegment     = -1;
        indexStart            = indexEnd;
        
    else

        deltaDate                 = dates(indexEnd) - dates(indexStart);

        if (deltaDate            >= thePeriod) && (indexEnd - indexStart + 1 >= expectedNumberOfObservationsPerSegment)
            % accept new degment
            if counterSegment    == 0
                indexStartSegment = indexStart;
            end
            counterSegment  = counterSegment + 1;
            centerDates(counterSegment)  = mean(dates(indexStart : indexEnd));
            medianFluxes(counterSegment) = median(flux(indexStart : indexEnd));
            indexStart      = indexEnd + 1;
            indexEnd        = indexStart;
        end
    end
    indexEndMinusOne    = indexEnd;
    indexEnd            = indexEndMinusOne + 1;
end

% Last trended segments
if counterSegment   >= 2
    detrendIndexEnd  = detrendIndexStart + length(dates) - indexStartSegment;
    thePoly          = polyfit(centerDates(1 : counterSegment),medianFluxes(1 : counterSegment),1);
    detrendedDates(detrendIndexStart : detrendIndexEnd)      = dates(indexStartSegment : end);
    fittedLine       = polyval(thePoly,detrendedDates(detrendIndexStart : detrendIndexEnd));
    detrendedFlux(detrendIndexStart : detrendIndexEnd)       = flux(indexStartSegment : end) ./ fittedLine;
    detrendedFluxErrors(detrendIndexStart : detrendIndexEnd) = fluxErrors(indexStartSegment : indexEndMinusOne) ./ fittedLine;
end

if detrendIndexEnd > 0
    detrendedDates      = detrendedDates(1 : detrendIndexEnd);
    detrendedFlux       = detrendedFlux(1 : detrendIndexEnd);
    detrendedFluxErrors = detrendedFluxErrors(1 : detrendIndexEnd);
else
    detrendedDates      = [];
    detrendedFlux       = [];
    detrendedFluxErrors = [];
end

end