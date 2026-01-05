%--------------------------------------------------------------------------
% AJ_ComputeNetField_GF
%
% Computes the dyadic Green‑function response Gdp for each dipole in the
% system, evaluated on a 2D plane defined by (x,y,z). This routine returns
% ∂E/∂p for every dipole, which is required for assembling total fields and
% for adjoint‑based gradient calculations.
%
% INPUTS:
%   centers   - N×3 array of dipole positions
%   x, y, z   - Sampling coordinates; exactly one must be scalar so that
%               the evaluation plane is well‑defined
%   Einc      - Struct describing the incident field:
%                   amp, theta, phi, polarization, lambda, type
%   eps_back  - Background permittivity
%   comp      - Struct controlling Green‑function evaluation:
%                   .solveDDAwithSub
%                   .ComputationalMethod
%                   .dxFactor
%                   .minNumPoints
%
% DESCRIPTION:
%   • Determines the orientation of the evaluation plane based on which of
%     x, y, z is scalar, and computes the corresponding output dimensions
%     (numr × numc).
%
%   • Constructs a flattened coordinate list `coords` containing all
%     (x,y,z) points in the same ordering used by the Green‑function
%     routines.
%
%   • For each dipole j:
%         – Calls AJ_DipoleFieldInPlane_GF to compute the dyadic Green
%           tensor G(x,y,z | r_j), i.e., the field produced by dipole j at
%           every point on the plane.
%         – Stores the result in Gdp(j,:,:,:,:).
%
%   • Uses `parfor` when interpolation is *not* used, since the Green‑
%     function evaluation is independent for each dipole and parallelizable.
%
% OUTPUT:
%   Gdp  - N × numr × numc × 3 × 3 array containing the dyadic Green
%          function for each dipole at every point on the evaluation plane.
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • This routine computes only the Green‑function response, not the total
%     field; the total field is assembled later using dipole moments.
%   • The coordinate‑flattening step ensures consistent indexing between
%     Green‑function evaluation and field‑assembly routines.
%
%--------------------------------------------------------------------------

function Gdp = AJ_ComputeNetField_GF(centers,x,y,z,Einc,...
    eps_back,comp)

lambda = Einc.lambda;
[numParticles,~] = size(centers);

numx = length(x);
numy = length(y);
numz = length(z);

if isscalar(x)
    numr = numz;
    numc = numy;
elseif isscalar(y)
    numr = numx;
    numc = numz;
elseif isscalar(z)
    numr = numy;
    numc = numx;
end

%Define set of coordinates where field will be evaluated:
coords = zeros(numx*numy*numz,3);
for xx=1:numx
    for yy=1:numy
        for zz=1:numz
            coords((xx-1)*numy*numz + (yy-1)*numz + zz, :) = [x(xx),y(yy),z(zz)];
        end
    end
end


Gdp = zeros(numParticles,numr,numc,3,3);
    if ~strcmp(comp.ComputationalMethod,'Interpolation')
        parfor j=1:numParticles %%can be replace with PARFOR
                Gdp(j,:,:,:,:) = AJ_DipoleFieldInPlane_GF(x,y,z,coords,...
                    centers(j,:),lambda,eps_back,comp);
        end
    else
        for j=1:numParticles
                Gdp(j,:,:,:,:) = AJ_DipoleFieldInPlane_GF(x,y,z,coords,...
                    centers(j,:),lambda,eps_back,comp); 
        end
    end
end
    

