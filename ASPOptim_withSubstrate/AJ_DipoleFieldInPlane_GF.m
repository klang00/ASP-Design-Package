%--------------------------------------------------------------------------
% AJ_DipoleFieldInPlane_GF
%
% Computes the dyadic Green’s function G for the electric field generated
% by a dipole located at r0, evaluated on a 2D plane defined by (x,y,z).
% Supports free‑space, reflected, and transmitted contributions depending on
% whether the observation point lies above or below a planar substrate.
%
% INPUTS:
%   x, y, z     - Sampling coordinates; exactly one must be scalar so that
%                 the evaluation plane is well‑defined
%   coords      - Flattened list of (X,Y,Z) coordinates matching mesh order
%   r0          - Dipole source position [x0, y0, z0]
%   lambda      - Free‑space wavelength
%   eps_back    - Background permittivity
%   comp        - Struct controlling Green‑function evaluation:
%                   .solveDDAwithSub
%                   .ComputationalMethod
%                   .GFWithSub_CylindricalCoord_interptype
%                   .dxFactor, .minNumPoints
%
% DESCRIPTION:
%   • Determines the evaluation plane orientation based on which of x,y,z
%     is scalar, and constructs the corresponding meshgrid.
%
%   • Initializes containers for reflected (G_ref) and transmitted (G_tra)
%     Green’s tensors.
%
%   • If substrate interactions are enabled:
%         – For Cartesian‑coordinate Green functions:
%               * Computes free‑space Green’s tensor G_fs once.
%               * For each grid point, selects either reflected or
%                 transmitted Green function depending on the sign of z.
%               * Suppresses free‑space contribution inside the substrate.
%
%         – For Interpolation mode:
%               * Uses precomputed Green‑function tables via
%                 GreenFunsInterpolation.
%               * Handles z>0 (reflection) and z<0 (transmission) cases.
%
%         – For Cylindrical‑coordinate Green functions:
%               * Supports two interpolation modes:
%                     'ZPlane' → evaluate entire plane at once
%                     'Point'  → evaluate each point individually
%               * Suppresses free‑space term inside the substrate.
%
%   • If substrate interactions are disabled:
%         – Returns only the free‑space Green’s function.
%
% OUTPUT:
%   G   - numr × numc × 3 × 3 dyadic Green’s tensor at all grid points
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • coords must correspond to the same ordering as the meshgrid used.
%   • In the substrate (z < 0), only the transmitted Green function is used.
%   • Free‑space Green’s function is computed once per plane for efficiency.
%
%--------------------------------------------------------------------------

function G = AJ_DipoleFieldInPlane_GF(x,y,z,coords,r0,lambda,eps_back,comp)

k_back = 2*pi*sqrt(eps_back)/lambda;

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

G_ref = zeros(numr,numc,3,3);
G_tra = zeros(numr,numc,3,3);

if comp.solveDDAwithSub
switch comp.ComputationalMethod
        case 'GreenFunction_CartesianCoord'
            G_fs = FreeSpaceGreenFunction(k_back,r0,X,Y,Z); %This updated function is faster because it is outside the loop
            if comp.solveDDAwithSub
                for j = 1:numr
                    for i = 1:numc 
                        numgrid = j+(i-1)*numr;
                        if coords(numgrid,3)>=0
                            G_ref(j,i,:,:) = RefGreenFunction(coords(numgrid,:),r0,[],[],[],eps_back,lambda,comp);
                        else
                            G_tra(j,i,:,:) = TraGreenFunction(coords(numgrid,:),r0,[],[],[],eps_back,lambda,comp);
                            G_fs(j,i,:,:) = 0; %In the substrate (transmitted part), there is no free-space contribution
                        end
                    end
                end
            end
            G = G_fs + G_ref + G_tra;

         case 'Interpolation'
            G_fs = FreeSpaceGreenFunction(k_back,r0,X,Y,Z);
            x_temp = x-r0(1);
            y_temp = y-r0(2);
            if isscalar(z)
                if z>=0
                   G_ref = GreenFunsInterpolation(x_temp,y_temp,r0(3),z,comp,1); %%This interp in Z might be wrong, NEED to CHECK!!!
                   G = G_ref+G_fs;
                else
                   G_tra = GreenFunsInterpolation(x_temp,y_temp,r0(3),z,comp,0);
                   G = G_tra;
                end
            else
                error('The surface normal vector have to be along z-axis');
            end

        case  'GreenFunction_CylindricalCoord'
            G_fs = FreeSpaceGreenFunction(k_back,r0,X,Y,Z); %This updated function is faster because it is outside the loop
            switch comp.GFWithSub_CylindricalCoord_interptype
                case 'ZPlane'
                if z>=0
                    G_ref = RefGreenFunction([],r0,x,y,z,eps_back,lambda,comp);
                else
                    G_tra = TraGreenFunction([],r0,x,y,z,eps_back,lambda,comp);
                    G_fs = zeros(numr,numc,3,3);
                end
                case 'Point'
                for j = 1:numr
                    for i = 1:numc 
                        numgrid = j+(i-1)*numr;
                        if coords(numgrid,3)>=0
                            G_ref(j,i,:,:) = RefGreenFunction(coords(numgrid,:),r0,[],[],[],eps_back,lambda,comp);
                        else
                            G_tra(j,i,:,:) = TraGreenFunction(coords(numgrid,:),r0,[],[],[],eps_back,lambda,comp);
                            G_fs(j,i,:,:) = 0; %In the substrate (transmitted part), there is no free-space contribution
                        end
                    end  
                end
            end
           G = G_fs + G_ref + G_tra;

   otherwise
        error('Unknown computational method.')
end

else
    G = FreeSpaceGreenFunction(k_back,r0,X,Y,Z);
end
   
end

