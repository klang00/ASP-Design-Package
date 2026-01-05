% DipoleFieldInPlane computes the electric and magnetic fields produced by a
% dipole source in a specified observation plane, with optional substrate effects.
%
% Inputs:
%   p        - 1x3 vector of dipole moment components [px, py, pz].
%   r0       - 1x3 vector specifying dipole source position (meters).
%   lambda   - Wavelength of incident light (meters).
%   eps_back - Background permittivity of the medium.
%   sub      - Struct describing substrate properties (sub.exists = true/false).
%   X, Y, Z  - Coordinates defining the observation plane/grid (scalars or arrays).
%   comp     - Computational settings (e.g., flags for DDA with substrate).
%
% Outputs:
%   eField   - Electric field distribution over the observation plane,
%              returned as [numr x numc x 3] array (Ex, Ey, Ez).
%   hField   - Magnetic field distribution over the observation plane,
%              returned as [numr x numc x 3] array (Hx, Hy, Hz).
%              Only computed if requested (nargout > 1).
%
% Method:
%   - Determines whether substrate effects should be included based on input flags.
%   - Calls the appropriate Green’s function routine:
%       * GreensFuncNoSub for free-space propagation.
%       * GreensFuncWithSubstrate for layered media with substrate.
%   - Constructs the dyadic Green’s function (G) and its curl (DelCrossG).
%   - Computes the electric field via:
%       E = ( (2πc / λ)^2 * μ * μ0 ) * G * p
%   - Optionally computes the magnetic field via:
%       H = ( -i * (2πc / λ) ) * (∇×G) * p
%   - Supports both scalar and array inputs for X, Y, Z to define 2D or 3D grids.
%
% Notes:
%   - All units are SI (meters, seconds, etc.).
%   - Substrate support requires comp.solveDDAwithSub = true and sub.exists = true.
%   - Useful for evaluating dipole radiation patterns, near-field distributions,
%     and substrate-modified scattering in nanophotonic simulations.

function [eField,hField] = DipoleFieldInPlane(p,r0,lambda,eps_back,sub,X,Y,Z,comp)
c = 2.99792458e8; %m/s
mu = 1;
mu0 = 4*pi*1e-7; %m kg s^-2 A^-2
eps0 = 8.854188e-12; %F/m


if (not(sub.exists)) || not(comp.solveDDAwithSub) %Do not consider substrate in calculation
    if nargout == 1 %Only calculate E-fields
        G = GreensFuncNoSub(r0,lambda,eps_back,X,Y,Z);
    else %Calculate E and H fields
        [G,DelCrossG] = GreensFuncNoSub(r0,lambda,eps_back,X,Y,Z);
    end
    [numr,numc,~,~] = size(G);
    
    
else %Consider substrate in calculation
    %Determine what the rows and columns of the data plane correspond to in
    %real space:
    if isscalar(Z)
        [numr,numc] = size(X);
    else
        if isscalar(X)
            [numr,numc] = size(Y);
            zrange = Z(:,1);
        elseif isscalar(Y)
            [numr,numc] = size(X);
            zrange = Z(1,:);
        end

        G = zeros(numr,numc,3,3);
    end   

    if nargout == 1 %Only calculate E-fields
        if isscalar(Z)
            G = GreensFuncWithSubstrate(r0,lambda,eps_back,...
                sub,X(1,:),Y(:,1),Z,comp);
        else
            for zz=1:length(zrange)
                if isscalar(X)
                    G(zz,:,:,:) = GreensFuncWithSubstrate(r0,lambda,eps_back,...
                        sub,X,Y(1,:),zrange(zz),comp);
                elseif isscalar(Y)        
                    G(:,zz,:,:) = GreensFuncWithSubstrate(r0,lambda,eps_back,...
                        sub,X(:,1),Y,zrange(zz),comp);
                end
            end
        end

    else %Also calculate h-fields
        if isscalar(Z)
            [G,DelCrossG] = GreensFuncWithSubstrate(r0,lambda,eps_back,...
                sub,X(1,:),Y(:,1),Z,comp);
        else
            DelCrossG = zeros(numr,numc,3,3);
            for zz=1:length(zrange)
                if isscalar(X)
                    [G(zz,:,:,:),DelCrossG(zz,:,:,:)] = ...
                        GreensFuncWithSubstrate(r0,lambda,eps_back,...
                        sub,X,Y(1,:),zrange(zz),comp);
                elseif isscalar(Y)        
                    [G(:,zz,:,:),DelCrossG(:,zz,:,:)] = ...
                        GreensFuncWithSubstrate(r0,lambda,eps_back,...
                        sub,X(:,1),Y,zrange(zz),comp);
                end
            end
        end
    end
end

%Calculate E-fields from Green's Function
efact = (2*pi*c/lambda)^2*mu*mu0;
eField = zeros(numr,numc,3);
eField(:,:,1) = efact*(G(:,:,1,1)*p(1) + G(:,:,1,2)*p(2) + G(:,:,1,3)*p(3));
eField(:,:,2) = efact*(G(:,:,2,1)*p(1) + G(:,:,2,2)*p(2) + G(:,:,2,3)*p(3));
eField(:,:,3) = efact*(G(:,:,3,1)*p(1) + G(:,:,3,2)*p(2) + G(:,:,3,3)*p(3));

if nargout > 1 %Also calculate H-fields
    hfact = -1i*(2*pi*c/lambda);
    hField = zeros(numr,numc,3);
    hField(:,:,1) = hfact*(DelCrossG(:,:,1,1)*p(1) + DelCrossG(:,:,1,2)*p(2) + DelCrossG(:,:,1,3)*p(3));
    hField(:,:,2) = hfact*(DelCrossG(:,:,2,1)*p(1) + DelCrossG(:,:,2,2)*p(2) + DelCrossG(:,:,2,3)*p(3));
    hField(:,:,3) = hfact*(DelCrossG(:,:,3,1)*p(1) + DelCrossG(:,:,3,2)*p(2) + DelCrossG(:,:,3,3)*p(3));
end

