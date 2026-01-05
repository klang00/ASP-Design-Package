function [centers, materials, diameters, packedVars] = AddParticle(...
    centers, materials, diameters, whatIsVariable, particleGap, newDia, ...
    newMaterial, newLocation,xrange,yrange,zrange)

%Note - this currently only works for adding a particle in 3D.

maxTries = 1e3; %Maximum number of times to try to place a particle without an intersection
tolerance = 1e-11; %tolerance is already built into the NonlinConstrDDA function

if isempty(centers)
    numPart = 1;
else
    [numPart,~] = size(centers);
    
    packedVars = PackOptimVars(centers,diameters,numPart,whatIsVariable);
    overlaps = NonlinConstrDDA(packedVars,particleGap,numPart,whatIsVariable,[],newDia); %overlaps returned in um
    if any(overlaps*1e-6 > tolerance)
        error('Existing configuration already infeasible.')
    end
    
    %Add new particle:
    numPart = numPart+1;
end

centers(numPart,:) = newLocation;
materials(numPart) = {newMaterial};
diameters(numPart) = newDia;

packedVars = PackOptimVars(centers,diameters,numPart,whatIsVariable);

overlaps = NonlinConstrDDA(packedVars,particleGap,numPart,whatIsVariable,[],newDia);
if any(overlaps*1e-6 > tolerance)
    warning('Cannot add particle in desired location. Searching for a random location.')
end

numTries = 1;
while any(overlaps*1e-6 > tolerance) && (numTries <= maxTries)
    centers(numPart,1) = xrange(1) + rand(1)*(xrange(2)-xrange(1));
    centers(numPart,2) = yrange(1) + rand(1)*(yrange(2)-yrange(1));
    centers(numPart,3) = zrange(1) + rand(1)*(zrange(2)-zrange(1));
    
    packedVars = PackOptimVars(centers,diameters,numPart,whatIsVariable);
    overlaps = NonlinConstrDDA(packedVars,particleGap,numPart,whatIsVariable,[],newDia);
    numTries = numTries+1;
end
fprintf('%d tries to place particle.\n',numTries);
if numTries > maxTries
    error('Exceeded maximum number of tries to place particle.');
end

