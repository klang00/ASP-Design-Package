%--------------------------------------------------------------------------
% FreeSpaceGreenFunction
%
% Computes the free‑space electric dyadic Green’s function G and, if
% requested, the curl of the Green’s function ∇×G for a source located at
% r0 and observation points defined by (X,Y,Z). The expressions follow the
% standard closed‑form results in Section 8.3.1 of PNO for homogeneous,
% isotropic media.
%
% INPUTS:
%   k      - Wavenumber in the background medium
%   r0     - Source position [x0, y0, z0]
%   X,Y,Z  - Observation coordinates; at least one must be scalar so that
%            the output grid size is well‑defined
%
% DESCRIPTION:
%   • Computes displacement vector R = r − r0 and its magnitude |R|.
%   • Handles the singular case R = 0 by returning zero tensors.
%   • Evaluates the standard free‑space dyadic Green’s function:
%         G = (exp(ikR)/(4πR)) [ (1 + (ikR−1)/(k²R²)) I
%                                + ((3−3ikR−k²R²)/(k²R⁴)) R⊗R ]
%   • If requested, computes the curl of the Green’s function using
%     analytical expressions (Eq. 8.57 in PNO):
%         ∇×G = (exp(ikR)/(4πR)) (k/R)(i − 1/(kR)) (R × I)
%
% OUTPUTS:
%   G          - numr × numc × 3 × 3 dyadic Green’s tensor
%   DelCrossG  - numr × numc × 3 × 3 tensor of ∇×G (returned only if needed)
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • The function supports vectorized evaluation over 2D grids.
%   • Symmetry of the dyadic is enforced explicitly (G_ij = G_ji).
%
%--------------------------------------------------------------------------
function [G,DelCrossG] = FreeSpaceGreenFunction(k,r0,X,Y,Z)
%See section 8.3.1 in PNO for derivation of these expressions
%k is the wavenumber in the background media

Rx = X-r0(1);
Ry = Y-r0(2);
Rz = Z-r0(3);

R = sqrt(Rx.^2 + Ry.^2 + Rz.^2);

if isscalar(X)&&isscalar(Y)&&isscalar(Z)&&(R==0)
    if nargout == 1
        G = zeros(1,1,3,3);
    else
        G = zeros(1,1,3,3);
        DelCrossG = zeros(1,1,3,3);
    end      
else
        if isscalar(Z)
            [numr,numc] = size(X);
        elseif isscalar(X)
            [numr,numc] = size(Y);
        elseif isscalar(Y)
            [numr,numc] = size(X);
        else
            error('At least one of X,Y,Z must be a scalar.');
        end

        G = zeros(numr,numc,3,3);

        Gfact1 = exp(1i*k*R) ./ (4*pi*R);
        Gfact2 = (1+ (1i*k*R-1)./(k^2*R.^2));
        Gfact3 = (3-3*1i*k*R-k^2.*R.^2)./(k^2*R.^4);

        G(:,:,1,1) = Gfact1.*(Gfact2 + Gfact3.*Rx.^2);
        G(:,:,1,2) = Gfact1.*(0 + Gfact3.*Rx.*Ry);
        G(:,:,1,3) = Gfact1.*(0 + Gfact3.*Rx.*Rz);
        G(:,:,2,1) = G(:,:,1,2);
        G(:,:,2,2) = Gfact1.*(Gfact2 + Gfact3.*Ry.^2);
        G(:,:,2,3) = Gfact1.*(0 + Gfact3.*Ry.*Rz);
        G(:,:,3,1) = G(:,:,1,3);
        G(:,:,3,2) = G(:,:,2,3);
        G(:,:,3,3) = Gfact1.*(Gfact2 + Gfact3.*Rz.^2);

        if nargout > 1
            DelCrossG = zeros(numr,numc,3,3);

            DelCrossG_prefactor = exp(1i*k*R)./(4*pi*R).*(k./R).*...
                (1i-(1./(k*R))); %Eqn 8.57 from PNO

            DelCrossG(:,:,1,2) = -DelCrossG_prefactor.*Rz;
            DelCrossG(:,:,1,3) = DelCrossG_prefactor.*Ry;
            DelCrossG(:,:,2,1) = DelCrossG_prefactor.*Rz;
            DelCrossG(:,:,2,3) = -DelCrossG_prefactor.*Rx;
            DelCrossG(:,:,3,1) = -DelCrossG_prefactor.*Ry;
            DelCrossG(:,:,3,2) = DelCrossG_prefactor.*Rx;   
        end
    end
end


