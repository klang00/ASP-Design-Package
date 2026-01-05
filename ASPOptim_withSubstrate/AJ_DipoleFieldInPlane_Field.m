%--------------------------------------------------------------------------
% AJ_DipoleFieldInPlane_Field
%
% Computes the scattered electric field Esca (and optionally the scattered
% magnetic field Hsca) produced by a single dipole with moment p, evaluated
% on a 2D plane defined by (x,y,z). The routine supports free‑space
% calculations fully, and provides error messages for substrate‑dependent
% H‑field calculations that are not yet implemented.
%
% INPUTS:
%   x, y, z   - Sampling coordinates; exactly one must be scalar so that
%               the evaluation plane is well‑defined
%   G         - Dyadic Green’s function evaluated on the plane
%   p         - Dipole moment vector [px, py, pz]
%   r0        - Dipole source position [x0, y0, z0]
%   lambda    - Free‑space wavelength
%   eps_back  - Background permittivity
%   comp      - Struct controlling Green‑function evaluation:
%                   .solveDDAwithSub
%                   .ComputationalMethod
%                   .dxFactor
%                   .minNumPoints
%
% DESCRIPTION:
%   • Determines the orientation of the evaluation plane based on which of
%     x, y, z is scalar, and constructs the corresponding meshgrid.
%
%   • Computes the scattered electric field using:
%         Esca = (ω² μ μ₀) G · p
%     where G is the dyadic Green’s function at each grid point.
%
%   • If magnetic‑field output is requested (nargout > 1):
%         – With substrate interactions enabled:
%               * H‑field computation is not implemented; an error is thrown.
%         – Without substrate:
%               * Computes ∇×G using FreeSpaceGreenFunction
%               * Uses the identity:
%                     Hsca = −i ω (∇×G) · p
%
% OUTPUTS:
%   Esca   - numr × numc × 3 scattered electric‑field components
%   Hsca   - numr × numc × 3 scattered magnetic‑field components
%            (returned only if requested and substrate is disabled)
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • Substrate‑dependent H‑field calculations are not implemented in any
%     Green‑function mode and will trigger an explicit error.
%   • G must already be evaluated on the plane before calling this routine.
%
%--------------------------------------------------------------------------

function [Esca,Hsca] = AJ_DipoleFieldInPlane_Field(x,y,z,G,p,r0,lambda,eps_back,comp)

mu = 1;
mu0 = 4*pi*1e-7; %N/A
c = 2.99792458e8;
efact = (2*pi*c/lambda)^2*mu*mu0;
k_back = 2*pi*sqrt(eps_back*mu)/lambda;

numx = length(x);
numy = length(y);
numz = length(z);

if isscalar(x)
    X = x;
    numr = numz;
    numc = numy;
    [Y,Z] = meshgrid(y,z);
elseif isscalar(y)
    Y = y;
    numr = numx;
    numc = numz;
    [Z,X] = meshgrid(z,x);
elseif isscalar(z)
    Z = z;
    numr = numy;
    numc = numx;
    [X,Y] = meshgrid(x,y);
end

Esca = zeros(numr,numc,3);

if nargout > 1 %Only calculate E-fields, no H-fields
    if comp.solveDDAwithSub
    switch comp.ComputationalMethod
        case 'GreenFunction_CartesianCoord'
                error('H-field calculations with substrate not implemented yet.')  
        case 'Interpolation'
                error('No lookup table created for H-Fields');
         case  'GreenFunction_CylindricalCoord'
                error('H-field calculations with substrate not implemented yet.')  
        otherwise
                error('Unknown computational method.');
    end
    else
        [G,DelCrossG] = FreeSpaceGreenFunction(k_back,r0,X,Y,Z); 
        hfact = -1i*(2*pi*c/lambda);
        Hsca = zeros(numr,numc,3);
        Hsca(:,:,1) = hfact*(DelCrossG(:,:,1,1)*p(1) + DelCrossG(:,:,1,2)*p(2) + DelCrossG(:,:,1,3)*p(3));
        Hsca(:,:,2) = hfact*(DelCrossG(:,:,2,1)*p(1) + DelCrossG(:,:,2,2)*p(2) + DelCrossG(:,:,2,3)*p(3));
        Hsca(:,:,3) = hfact*(DelCrossG(:,:,3,1)*p(1) + DelCrossG(:,:,3,2)*p(2) + DelCrossG(:,:,3,3)*p(3));
    end
end

Esca(:,:,1) = efact*(G(:,:,1,1)*p(1)+G(:,:,1,2)*p(2)+G(:,:,1,3)*p(3));
Esca(:,:,2) = efact*(G(:,:,2,1)*p(1)+G(:,:,2,2)*p(2)+G(:,:,2,3)*p(3));
Esca(:,:,3) = efact*(G(:,:,3,1)*p(1)+G(:,:,3,2)*p(2)+G(:,:,3,3)*p(3));

end

