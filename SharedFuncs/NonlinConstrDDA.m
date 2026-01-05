%Note if we have analytical gradient constraints that would be helpful

%vars is the vector of the concatenation of all optimization variables:
%  centers: a 3N length vector of the x,y,z coordinates of each particle:
%          [x1;x2;...;xN;y1;y2;...yN;z1;z2;...zN]
%  diameters: an N length vector of the diameters of each particle

%particleGap is the minimum gap between particles (to account for linkers)
%N is number of particles
%z_coord is z-coordinate of particles if they are constrained to a plane

function [ineqConst,eqConst,gradIneqConst,gradEqConst] = ...
    NonlinConstrDDA(vars,particleGap,N,whatIsVariable,z_coord,fixedDia)

tolerance = 2e-9; %Ok for particle gap to be smaller by this distance (to allow for numerical errors)

[centers,diameters] = UnpackOptimVars(vars, N, whatIsVariable, z_coord, fixedDia);

%Calculate particle center-to-center distances:
Xmat = repmat(centers(:,1),1,N);
Ymat = repmat(centers(:,2),1,N);
Zmat = repmat(centers(:,3),1,N);
interpartDist = sqrt((Xmat-Xmat.').^2 + (Ymat-Ymat.').^2 + (Zmat-Zmat.').^2);

%Calculate minimum acceptable separations:
Dmat = repmat(diameters.',1,N);
distFloors = Dmat/2 + Dmat.'/2; %sets floor equal to the sum of the two particle radii
distFloors = distFloors + particleGap; %Require gap for linkers
distFloors = distFloors - diag(diag(distFloors)); %set elements on the diagonal to zero
distFloors = distFloors - tolerance; %Include tolerance for numerical errors

%Every element of this matrix should be <= 0 to satisfy constraints:
distanceConst = distFloors - interpartDist;

%Convert upper-triangular part (without the diagonal) of distance Const to a vector:
distanceConst = distanceConst(triu(true(N,N),1));

ineqConst = distanceConst*1e6; %Return distance constraint violation in um
eqConst = [];

if nargout > 2
    switch whatIsVariable
        case '3DFixedDiameter'
            error(['Constraint gradients not yet implmemented for ' ...
                'these varaiable parameters.']);
            gradIneqConst = zeros(length(vars), length(ineqConst));
        otherwise
            error(['Constraint gradients not yet implmemented for ' ...
                'these varaiable parameters.']);
    end
end