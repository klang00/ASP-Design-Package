%--------------------------------------------------------------------------
% AJ_EFieldAtDiffAngle
%
% Computes the electric field distribution, dipole moments, and Green‑
% function sensitivities for a set of incident angles onto an array of
% dipoles.
%
% INPUTS:
%   thetaIncidentRange   - Array of incidence angles (radians)
%   materials            - Cell array of material names for each particle
%   diameters            - Cell array of particle size parameters
%   Einc                 - Struct describing the incident plane wave
%   eps_particles        - Particle permittivities (used when optimizing materials)
%   eps_back             - Background permittivity
%   x, y, z              - Sampling coordinates for field evaluation
%   centers              - N×3 array of dipole positions
%   comp                 - Struct controlling Green‑function evaluation
%   PolarizabilityType   - Struct specifying polarizability model and geometry
%   textOutput           - Boolean flag for printing timing information
%   varsToBeOptimized    - String specifying which parameters are being optimized
%
% DESCRIPTION:
%   • Computes particle polarizabilities α based on the optimization mode:
%         – diameter‑dependent
%         – material‑dependent
%         – center‑dependent
%         – combinations of the above
%
%   • Precomputes Green‑function matrices:
%         D, R, Dia = AJ_SolveDDA_GF(...)
%     These are independent of incidence angle and reused for all angles.
%
%   • Computes Green‑function sensitivities Gdp at the primary z‑plane.
%
%   • For each incidence angle:
%         – Updates Einc.theta and Einc.phi
%         – Computes incident field at particle centers
%         – Solves the DDA system for dipole moments p using AJ_SolveDDA
%         – Computes total electric field E(x,y,z) using AJ_ComputeNetField
%         – Stores results in Eall_Angle(:,:,:,i)
%
%   • Repeats the above at a slightly shifted plane z_curl = z − 1 nm
%     to obtain Eall_Angle_curl and Gdp_curl, required for curl‑based
%     adjoint sensitivity calculations.
%
% OUTPUTS:
%   Eall_Angle            - Electric field E(x,y,z) for each incidence angle
%   Eall_Angle_curl       - Electric field E(x,y,z_curl) for curl evaluation
%   EincAtParticles_Angle - Incident field at particle centers for each angle
%   ZMatrix, DRMatrix     - DDA system matrices (Green‑function only)
%   Gdp, Gdp_curl         - Green‑function sensitivities at z and z_curl
%   alphas                - Particle polarizabilities
%   z_curl                - Secondary z‑plane used for curl(H)
%
% NOTES:
%   • Green‑function matrices are computed once because they do not depend
%     on incidence angle, improving efficiency for multi‑angle simulations.
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • This routine is typically followed by AJ_HFieldCal for adjoint
%     magnetic‑field and gradient evaluation.
%
%--------------------------------------------------------------------------
function [Eall_Angle,Eall_Angle_curl,EincAtParticles_Angle,ZMatrix,DRMatrix,Gdp,Gdp_curl,alphas,z_curl] = AJ_EFieldAtDiffAngle(thetaIncidentRange,materials,diameters,Einc,...
                                            eps_particles,eps_back,x,y,z,centers,comp,PolarizabilityType,textOutput,varsToBeOptimized)

eps0 = 8.854187e-12;
numParticles = length(materials);
lambda = Einc.lambda;
%%This functions can be further simplified because the green's function are
%%independent with incidence angle
switch varsToBeOptimized
    case 'diameters'
        alphas = ComputePolarizabilities(materials,diameters,Einc.lambda,eps_back,Einc,PolarizabilityType);
    case 'materials'
        alphas = zeros(numParticles);
        for p = 1:numParticles
            vol = 4*pi*(diameters{p}(1)/2)^3/3;
            alphacm = 3*vol*eps0*(eps_particles(p)-eps_back)/(eps_particles(p)+2*eps_back);
            alphas(p) = alphacm/(1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
        end
    case 'centers_2D'
        alphas = ComputePolarizabilities(materials,diameters,Einc.lambda,eps_back,Einc,PolarizabilityType);
    case 'centers'
        alphas = ComputePolarizabilities(materials,diameters,Einc.lambda,eps_back,Einc,PolarizabilityType);
    case 'diameters_centers'
        alphas = ComputePolarizabilities(materials,diameters,Einc.lambda,eps_back,Einc,PolarizabilityType);
    case 'materials_centers'
        alphas = zeros(numParticles);
        for p = 1:numParticles
            vol = 4*pi*(diameters{p}(1)/2)^3/3;
            alphacm = 3*vol*eps0*(eps_particles(p)-eps_back)/(eps_particles(p)+2*eps_back);
            alphas(p) = alphacm/(1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
        end
    case 'diameters_centers_materials'
        alphas = zeros(numParticles);
        for p = 1:numParticles
            vol = 4*pi*(diameters{p}(1)/2)^3/3;
            alphacm = 3*vol*eps0*(eps_particles(p)-eps_back)/(eps_particles(p)+2*eps_back);
            alphas(p) = alphacm/(1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
        end
end

pvecs = zeros(numParticles,3,length(thetaIncidentRange),1);
Eall_Angle = zeros(length(y),length(x),3,length(thetaIncidentRange));
EincAtParticles_Angle = zeros(numParticles,3,length(thetaIncidentRange));
[D,R,Dia] = AJ_SolveDDA_GF(centers,alphas,Einc.lambda,eps_back,comp);
comp.GFWithSub_CylindricalCoord_interptype = 'ZPlane';
Gdp = AJ_ComputeNetField_GF(centers,x,y,z,Einc,eps_back,comp);
for i = 1:length(thetaIncidentRange)
    tic
    %Define incidence angle
    Einc.theta = thetaIncidentRange(i)+pi; %angle from normal % 5*pi/6
    Einc.phi = 0; %azimuthal angle from x-axis
    
    EincAtParticles_Angle(:,:,i) = IncidentField_PlaneWave(centers,Einc,eps_back,comp);
    [pvecs(:,:,i),ZMatrix,DRMatrix] = AJ_SolveDDA(D,R,Dia,alphas,EincAtParticles_Angle(:,:,i),Einc.lambda,eps_back);
    fieldsToCompute = 'all';
    Eall_Angle(:,:,:,i) = AJ_ComputeNetField(centers,Gdp,pvecs(:,:,i),x,y,z,Einc,...
                           eps_back,fieldsToCompute,comp,textOutput);
    if textOutput   
        fprintf('Computed fields at incident angle %g degree: %g s.\n',thetaIncidentRange(i)*180/pi,toc);
    end
end

Eall_Angle_curl = zeros(length(y),length(x),3,length(thetaIncidentRange));
comp.GFWithSub_CylindricalCoord_interptype = 'ZPlane';
z_curl = z - 1e-9;
Gdp_curl = AJ_ComputeNetField_GF(centers,x,y,z_curl,Einc,eps_back,comp);

for i = 1:length(thetaIncidentRange)
    tic
    %Define incidence angle
    Einc.theta = thetaIncidentRange(i)+pi; %angle from normal % 5*pi/6
    Einc.phi = 0; %azimuthal angle from x-axis
    
    fieldsToCompute = 'all';
    Eall_Angle_curl(:,:,:,i) = AJ_ComputeNetField(centers,Gdp_curl,pvecs(:,:,i),x,y,z_curl,Einc,...
                           eps_back,fieldsToCompute,comp,textOutput);
end
end
