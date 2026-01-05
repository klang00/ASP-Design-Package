%--------------------------------------------------------------------------
% Substrate Test Run and Angular Sensitivity Evaluation
%
% This script performs a full DDA simulation for a nanoparticle
% array above a substrate. It loads a particle configuration, computes
% polarizabilities, solves the DDA system for multiple incidence angles, and
% evaluates the scattered and total fields on a monitor plane. Finally, it
% computes the Poynting vector and extracts the angular scattering response.
%
% STEPS:
%   1. Load particle geometry and material data.
%   2. Configure substrate properties and Green‑function evaluation method.
%   3. Define monitor plane (x,y,z) and numerical resolution.
%   4. Set simulation parameters (polarizability model, optimization mode,
%      incident‑field phase offset).
%   5. Compute dipole polarizabilities for all particles.
%   6. For each incidence angle:
%         – Compute incident field at particle centers
%         – Solve DDA system for induced dipoles
%         – Compute total electric field on the monitor plane
%   7. Compute magnetic field via curl(E) at z and z_curl.
%   8. Evaluate Poynting vector S = ½ Re(E × H*) and integrate over the plane.
%   9. Plot angular scattering power and spatial Poynting‑vector maps.
%
% INPUT FILES:
%   • Output design files from free-space design process
%
% OUTPUTS (in workspace):
%   Eall, Eall_curl          – total electric field at z and z_curl
%   Hall                     – magnetic field at z
%   PowerAtDiffAngle         – integrated Poynting flux vs. incidence angle
%   Poynting_3D              – spatial Poynting vector distribution
%
% NOTES:
%   • Uses cylindrical‑coordinate Green functions for substrate reflections.
%   • The monitor plane is located below the substrate (z < 0).
%   • thetaIncidentRange is defined in degrees and converted to radians.
%   • The script produces both spatial field maps and angular scattering plots.
%
%--------------------------------------------------------------------------

clear all; close all; clc;

% Load Structure File
eps_back = 1;

load("..\OutputData\Germanium Structure\Ge100NPStructure4.mat");

N = numParts;

%% Substrate properties:
comp.solveDDAwithSub = true;
comp.eps = 1.4496^2; % Fused Silica
comp.ComputationalMethod = 'GreenFunction_CylindricalCoord';  %also could be 'Interpolation' or 'GreenFunction_CartesianCoord'
comp.IntegralMethod = 'trapz'; %Method for calculating integrals in reflected Green's function. 
                                     %could be 'trapz', 'quad2d'

%% Monitor size and location
x = linspace(-0.5e-6,0.5e-6,102);
y = linspace(-0.5e-6,0.5e-6,108);
z = -200e-9;

dx = x(2)-x(1);
dy = y(2)-y(1);

NumthetaIncident = 11;
thetaIncidentRange = linspace(-45,45,NumthetaIncident).*pi./180 + pi;


%% Simulation Parameters

PolarizabilityType.model = 'FCD'; 
PolarizabilityType.volumn = 'sphere';
textOutput = 'true';
varsToBeOptimized = 'centers';
Einc.FDTDglobalphase = 150*1e-9;


centers = [newVars(1:N)' newVars((N + 1):(2*N))' newVars((2*N + 1):(3*N))'].*1e-9;
diameters = num2cell(particleDia.*ones(1,N));
eps_particles = [];


%% Compute Angular Sensitivity
[Eall,Eall_curl,EincAtParticles,ZMatrix,DRMatrix,Gdp,Gdp_curl,alphas,z_curl] = AJ_EFieldAtDiffAngle(thetaIncidentRange,materials,diameters,Einc,...
                                             eps_particles,eps_back,x,y,z,centers,comp,PolarizabilityType,textOutput,varsToBeOptimized);

[Hall,~] = AJ_HFieldCal(Einc,thetaIncidentRange,x,y,z,z_curl,Eall,Eall_curl,Gdp,Gdp_curl);

PowerAtDiffAngle = zeros(1,length(thetaIncidentRange));

Poynting_3D = zeros(length(y),length(x),3,NumthetaIncident);
Poynting_integration = zeros(3,NumthetaIncident);
figure(100)
figure_col = ceil(NumthetaIncident/3);

for i = 1:NumthetaIncident
    Poynting_3D(:,:,:,i) = cross(squeeze(Eall(:,:,:,i)),squeeze(conj(Hall(:,:,:,i))),3);
    Poynting_integration(:,i) = -0.5*sum(sum(real(Poynting_3D(:,:,:,i))))*dx*dy;
    PowerAtDiffAngle(i) = Poynting_integration(3,i);
    subplot(figure_col,3,i)
    imagesc(1e9*x,1e9*y,abs(squeeze(Poynting_3D(:,:,3,i))));
    axis equal;
    axis tight;
    set(gca,'Ydir','normal');
    xlabel('x [nm]')
    ylabel('y [nm]')
    subplot_title = strcat('PoyntingZ at',{' '},num2str(thetaIncidentRange(i)*180/pi),' degree');
    title(subplot_title);
    colormap('jet');
    colorbar;
    clim('auto');
end

 figure; plot(thetaIncidentRange,PowerAtDiffAngle);