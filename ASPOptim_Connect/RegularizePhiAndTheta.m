% RegularizePhiAndTheta ensures spherical coordinate angles are expressed
% in a standard range while preserving the same 3D spatial direction.
%
% Inputs:
%   phiIn    - Azimuthal angle (radians), unrestricted.
%   thetaIn  - Polar angle (radians), may fall outside [0, pi].
%
% Outputs:
%   phiOut   - Regularized azimuthal angle in [0, 2*pi].
%   thetaOut - Regularized polar angle in [0, pi].
%
% Method:
%   - If theta is already in [0, pi], angles are returned unchanged.
%   - If theta is negative (≥ -pi), it is reflected into [0, pi] and phi
%     is shifted by π to preserve the same spatial direction.
%   - If theta is greater than π (≤ 2π), it is mapped back into [0, pi]
%     and phi is shifted by π.
%   - Any theta outside [-pi, 2π] triggers an error.

function [phiOut,thetaOut] = RegularizePhiAndTheta(phiIn,thetaIn)
if (thetaIn >= 0) && (thetaIn <= pi)
    thetaOut = thetaIn;
    phiOut = phiIn;
elseif (thetaIn < 0) && (thetaIn >= -pi)
    %Negative theta better written as positive theta and opposite phi
    thetaOut = -thetaIn;
    phiOut = mod(phiIn+pi, 2*pi);
elseif (thetaIn > pi) && (thetaIn <= 2*pi)
    %Better written as theta in [0,pi] with opposite phi
    thetaOut = 2*pi - thetaIn;
    phiOut = mod(phiIn+pi, 2*pi);
else
    error('thetaIn has an unexpected value.');
end
end

