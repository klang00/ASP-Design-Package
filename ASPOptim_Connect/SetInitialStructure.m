% SetInitialStructure generates random initial positions for a collection
% of spheres within a specified 3D field of view, enforcing non-overlap
% constraints based on sphere diameter and functionalization gap.
%
% Inputs:
%   N     - Number of spheres to place.
%   Dia   - Diameter of each sphere (meters).
%   pGap  - Minimum physical gap required between spheres (meters).
%   Xfov  - Extent of the field of view in the x-direction (meters).
%   Yfov  - Extent of the field of view in the y-direction (meters).
%   Zfov  - Maximum z-coordinate of the field of view (meters).
%   Zmin  - Minimum z-coordinate allowed for sphere placement (meters).
%
% Outputs:
%   xis   - 1xN vector of x-coordinates for sphere centers.
%   yis   - 1xN vector of y-coordinates for sphere centers.
%   zis   - 1xN vector of z-coordinates for sphere centers.
%
% Method:
%   - Initializes the first sphere at a random position within the field of view.
%   - Iteratively attempts to place each subsequent sphere:
%       * Randomly generates candidate coordinates within the field of view.
%       * Computes distances to all previously placed spheres.
%       * Accepts the candidate if no overlap occurs (distance ≥ Dia + pGap).
%       * Retries placement up to 200 times if overlaps are detected.
%   - Records the final coordinates of each sphere.
%   - Displays a warning message if a sphere could not be placed without overlap
%     after 200 attempts.
function [xis,yis,zis] = SetInitialStructure(N,Dia,pGap,Xfov,Yfov,Zfov,Zmin)
xis = zeros(1,N);
yis = xis; zis = xis;
xis(1) = (rand(1) - 1/2)*Xfov;
yis(1) = (rand(1) - 1/2)*Yfov;
zis(1) =  rand(1).*(Zfov - Zmin) + Zmin;

for n = 2:N
    k = 0;
    while k >= 0 && k <= 200
        xn = (rand(1) - 1/2)*Xfov;
        yn = (rand(1) - 1/2)*Yfov;
        zn =  rand(1).*(Zfov - Zmin) + Zmin;

        Rs = sqrt((xis(1:n) - xn).^2 + (yis(1:n) - yn).^2 + (zis(1:n) - zn).^2);
        OLs = sum(Rs < Dia + pGap);
        if OLs == 0
            k = -1;
        else
            k = k+1;
        end
    end
    xis(n) = xn; yis(n) = yn; zis(n) = zn;
    if k ~= -1
        Err = strcat('Particle',num2str(n),'overlapping');
        disp(Err);
    end
end
end