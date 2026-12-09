function fluxNormalised  = normaliseContinuum(dates,fluxes,fluxErrors, polyDegree)

N_SIGMA            = 10.;
MAX_ITERATIONS     = 100;

% first we divide the flux by its maximum and reduce wavelengths
% wavelenegths
centralDate  = (dates(1) + dates(end)) / 2.0;
halfTimeSpan = (dates(end) - dates(1)) / 2.0;
reducedDates = (dates - centralDate) / halfTimeSpan;

if isempty(fluxErrors)
    fluxErrors       = 1e-3 * median(fluxes) * ones(size(fluxes));
end

% an array of booleans to select pixels
selectedPixels    = true(size(reducedDates));
% Allocate the continuum
theContinuum      = zeros(size(reducedDates));
oldContinuum      = theContinuum;

iteration         = 1;
while iteration  <= MAX_ITERATIONS
    
    % Fill the design matrix
    designMatrix    = fillDesignMatrix;
    
    % The curvature matrix
    curvatureMatrix = designMatrix' * designMatrix;
    
    % The second side
    secondSide      = designMatrix' * (fluxes(selectedPixels) ./ fluxErrors(selectedPixels));
    
    % the polynomial coefficients
    thePolynomialCofficients  = curvatureMatrix \ secondSide;
    
%     varianceCovarianceMatrix = inverseCurvatureMatrix;
%     thePolynomialCofficients  = varianceCovarianceMatrix * secondSide;
    
    % Compute the new continuum
    computeContinuum;
    
%     figure(100)
%     clf
%     hold on
%     plot(wavelengths,fluxes)
%     plot(wavelengths,theContinuum,'r')
    
    % Redetermine the selected pixels
    havePixelChanged = refillSelectedPixels;
    
    if(~havePixelChanged)
        oldContinuum      = theContinuum;
        break;
    end
    
    if(sum(selectedPixels(1:floor(length(selectedPixels) / 10))) <= polyDegree) || (sum(selectedPixels(floor( 9 * length(selectedPixels) / 10) : end)) <= polyDegree)
        iteration    = iteration - 1;
        break;
    end
    
    oldContinuum     = theContinuum;
    iteration        = iteration + 1;

    % figure(1)
    % clf
    % hold on
    % fluxNormalised = fluxes ./ oldContinuum;
    % plot(wavelengths(selectedPixels), fluxNormalised(selectedPixels), 'k')
    % pause
end

if iteration == MAX_ITERATIONS
    error('Process does not converge')
else
    %disp(['converges after ',num2str(iteration),' iterations'])
    fluxNormalised = fluxes ./ oldContinuum;
    
end

%% =============================
    function havePixelChanged    = refillSelectedPixels
        
        havePixelChanged         = false;
        for iPixel               = 1 : length(reducedDates)
            
            lowerLimit           = theContinuum(iPixel) - N_SIGMA * fluxErrors(iPixel);
            goodPixel            = false;
            if(fluxes(iPixel)   >= lowerLimit)
                goodPixel        = true;
            end
            
            if (selectedPixels(iPixel) && ~goodPixel) || (~selectedPixels(iPixel) && goodPixel)
                havePixelChanged       = true;
                selectedPixels(iPixel) = goodPixel;
            end
        end
    end

%% ========================================================================
    function computeContinuum
        
        for iPixel                   = 1 : length(reducedDates)
            
            theContinuum(iPixel)     = thePolynomialCofficients(1);
            lambda                   = 1.;
            for degree               = 1 : polyDegree
                lambda               = lambda * reducedDates(iPixel);
                theContinuum(iPixel) = theContinuum(iPixel) + thePolynomialCofficients(degree + 1) * lambda;
            end
        end
    end

%% ========================================================================
    function designMatrix = fillDesignMatrix
        
        numberOfRows    = sum(selectedPixels);
        % The Jacobian matrix (design matrix)
        designMatrix    = zeros(numberOfRows,polyDegree + 1);
        
        counter         = 0;
        
        for iPixel      = 1 : length(reducedDates)
            if(selectedPixels(iPixel))
                
                counter                 = counter + 1;
                designMatrix(counter,1) = 1. / fluxErrors(iPixel);
                
                for degree = 1 : polyDegree
                    designMatrix(counter,1 + degree) = designMatrix(counter,degree) * reducedDates(iPixel);
                end
            end
        end
    end

end