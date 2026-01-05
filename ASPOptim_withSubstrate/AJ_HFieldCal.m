%--------------------------------------------------------------------------
% AJ_HFieldCal
%
% Computes the magnetic field H and the adjoint‑sensitivity term ∂H/∂p
% (via curl operations) for a set of incidence angles. This routine is used
% in adjoint‑based optimization to evaluate gradients of field‑dependent
% objectives with respect to dipole moments.
%
% INPUTS:
%   Einc               - Struct describing the incident field (lambda, etc.)
%   thetaIncidentRange - Array of incidence angles used in the simulation
%   x, y               - Spatial sampling coordinates in the transverse plane
%   z, z_curl          - Two z‑planes: one for H evaluation, one for curl(H)
%   Eall_Angle         - Electric field E(x,y,z) for each incidence angle
%   Eall_Angle_curl    - Electric field E(x,y,z_curl) for curl evaluation
%   Gdp                - Green‑function sensitivities ∂E/∂p at z
%   Gdp_curl           - Green‑function sensitivities ∂E/∂p at z_curl
%
% DESCRIPTION:
%   • Builds a 3‑D meshgrid for the two z‑planes used in the adjoint method.
%
%   • Computes the magnetic field via:
%         H = −(i / (ω μ)) curl(E)
%     for each incidence angle, storing the result in Hall_Angle.
%
%   • For each dipole i:
%         – Extracts the partial electric‑field contributions
%           (∂E/∂p_x, ∂E/∂p_y, ∂E/∂p_z) from Gdp and Gdp_curl.
%         – Computes curl(∂E/∂p_j) for j = x,y,z at both z‑planes.
%         – Stores the adjoint magnetic‑field sensitivities in
%           Gdp_curlH_Angle(i,:,:,:,:).
%
%   • Implements Eq. (26) of the adjoint‑method formulation, where the curl
%     of the Green‑function response is required for gradient evaluation.
%
% OUTPUTS:
%   Hall_Angle        - H‑field for each incidence angle at plane z
%                       (size: Ny × Nx × 3 × Nangles)
%   Gdp_curlH_Angle   - curl(∂E/∂p) evaluated at z for each dipole
%                       (size: Nparticles × Ny × Nx × 3 × 3)
%
% NOTES:
%   • Uses MATLAB’s built‑in curl() operator on the structured grid.
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • The two‑plane evaluation (z and z_curl) is required to compute
%     adjoint‑sensitivity terms consistently.
%   • All arrays are vectorized over incidence angle and dipole index.
%
%--------------------------------------------------------------------------
function [Hall_Angle,Gdp_curlH_Angle] = AJ_HFieldCal(Einc,thetaIncidentRange,x,y,z,z_curl,Eall_Angle,...
                                                    Eall_Angle_curl,Gdp,Gdp_curl)

c = 299792458;                                                
omega = c*2*pi/Einc.lambda;
mu0 = 4*pi*1e-7;
mu_n = 1;

[X,Y,Z] = meshgrid(x,y,[z z_curl]);

Hall = zeros(length(y),length(x),2,3,length(thetaIncidentRange));
Eall = zeros(length(y),length(x),2,3,length(thetaIncidentRange));

Eall(:,:,1,:,:) = Eall_Angle;
Eall(:,:,2,:,:) = Eall_Angle_curl;

for i = 1:length(thetaIncidentRange)
    Fx = squeeze(Eall(:,:,:,1,i));
    Fy = squeeze(Eall(:,:,:,2,i));
    Fz = squeeze(Eall(:,:,:,3,i));
    [Hall(:,:,:,1,i),Hall(:,:,:,2,i),Hall(:,:,:,3,i),~] = ...
        curl(X,Y,Z,Fx,Fy,Fz);
end

Hall_Angle= -1i*squeeze(Hall(:,:,1,:,:))/(omega*mu0*mu_n);

[numParticles,~,~,~,~] = size(Gdp);
PartialH_Ex_real = zeros(numParticles,length(y),length(x),2,3);
PartialH_Ey_real = zeros(numParticles,length(y),length(x),2,3);
PartialH_Ez_real = zeros(numParticles,length(y),length(x),2,3);
Gdp_curlH_Ex = zeros(numParticles,length(y),length(x),2,3);
Gdp_curlH_Ey = zeros(numParticles,length(y),length(x),2,3);
Gdp_curlH_Ez = zeros(numParticles,length(y),length(x),2,3);
Gdp_curlH_Angle = zeros(numParticles,length(y),length(x),3,3);
%%eq.26 in adjoint method (per incidence angle) 
for i = 1:numParticles
    PartialH_Ex_real(i,:,:,1,:) = Gdp(i,:,:,:,1);
    PartialH_Ey_real(i,:,:,1,:) = Gdp(i,:,:,:,2);
    PartialH_Ez_real(i,:,:,1,:) = Gdp(i,:,:,:,3);
    PartialH_Ex_real(i,:,:,2,:) = Gdp_curl(i,:,:,:,1);
    PartialH_Ey_real(i,:,:,2,:) = Gdp_curl(i,:,:,:,2);
    PartialH_Ez_real(i,:,:,2,:) = Gdp_curl(i,:,:,:,3);

    Fx = squeeze(PartialH_Ex_real(i,:,:,:,1));
    Fy = squeeze(PartialH_Ex_real(i,:,:,:,2));
    Fz = squeeze(PartialH_Ex_real(i,:,:,:,3));
    [Gdp_curlH_Ex(i,:,:,:,1),Gdp_curlH_Ex(i,:,:,:,2),Gdp_curlH_Ex(i,:,:,:,3),~] = ...
        curl(X,Y,Z,Fx,Fy,Fz);

    Fx = squeeze(PartialH_Ey_real(i,:,:,:,1));
    Fy = squeeze(PartialH_Ey_real(i,:,:,:,2));
    Fz = squeeze(PartialH_Ey_real(i,:,:,:,3));
    [Gdp_curlH_Ey(i,:,:,:,1),Gdp_curlH_Ey(i,:,:,:,2),Gdp_curlH_Ey(i,:,:,:,3),~] = ...
        curl(X,Y,Z,Fx,Fy,Fz);

    Fx = squeeze(PartialH_Ez_real(i,:,:,:,1));
    Fy = squeeze(PartialH_Ez_real(i,:,:,:,2));
    Fz = squeeze(PartialH_Ez_real(i,:,:,:,3));
    [Gdp_curlH_Ez(i,:,:,:,1),Gdp_curlH_Ez(i,:,:,:,2),Gdp_curlH_Ez(i,:,:,:,3),~] = ...
        curl(X,Y,Z,Fx,Fy,Fz);
end
Gdp_curlH_Angle(:,:,:,:,1) = squeeze(Gdp_curlH_Ex(:,:,:,1,:));
Gdp_curlH_Angle(:,:,:,:,2) = squeeze(Gdp_curlH_Ey(:,:,:,1,:));
Gdp_curlH_Angle(:,:,:,:,3) = squeeze(Gdp_curlH_Ez(:,:,:,1,:));
end
