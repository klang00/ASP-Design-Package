%--------------------------------------------------------------------------
% AJ_ComputeNetField
%
% Computes the total electric and magnetic fields (Eobs, Hobs) on a 2D
% observation plane for a system of dipoles. The total field is assembled
% from:
%
%       • The incident field (plane wave, dipoles, evanescent, etc.)
%       • The scattered field from all dipoles via the dyadic Green function
%
% This routine is the final forward‑model step in the DDA + adjoint
% pipeline, producing the observable fields for a given illumination.
%
% INPUTS:
%   centers        - N×3 array of dipole positions
%   Gdp            - Dyadic Green‑function responses ∂E/∂p for each dipole
%   pvecs          - N×3 array of induced dipole moments
%   x, y, z        - Sampling coordinates; exactly one must be scalar so
%                    that the evaluation plane is well‑defined
%   Einc           - Struct describing the incident field:
%                       amp, theta, phi, polarization, lambda, type
%   eps_back       - Background permittivity
%   fieldsIncluded - 'incident', 'scattered', or 'all'
%   comp           - Struct controlling Green‑function evaluation:
%                       .solveDDAwithSub
%                       .ComputationalMethod
%                       .dxFactor
%                       .minNumPoints
%   textOutput     - Boolean flag for printing progress information
%
% DESCRIPTION:
%   • Determines the orientation of the observation plane based on which of
%     x, y, z is scalar, and computes the output grid size (numr × numc).
%
%   • Constructs a flattened coordinate list `coords` containing all
%     (x,y,z) points in consistent ordering for Green‑function evaluation.
%
%   • Evaluates the incident field at all observation points using the
%     appropriate IncidentField_* routine depending on Einc.type.
%
%   • Initializes Eobs (and Hobs if requested).
%
%   • If fieldsIncluded includes 'incident':
%         – Maps the incident field from flattened indexing back to the
%           2D grid (numr × numc × 3).
%
%   • If fieldsIncluded includes 'scattered':
%         – For each dipole j:
%               * Uses AJ_DipoleFieldInPlane_Field to compute the scattered
%                 field from dipole j at all observation points.
%               * Supports parallelization when interpolation is not used.
%         – Sums contributions from all dipoles into Eobs (and Hobs if
%           substrate is not enabled).
%
%   • Substrate limitation:
%         – Magnetic‑field computation with substrate reflections is not
%           implemented and triggers an explicit error.
%
% OUTPUTS:
%   Eobs   - numr × numc × 3 total electric field on the observation plane
%   Hobs   - numr × numc × 3 total magnetic field (only if requested and
%            substrate interactions are disabled)
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • The scattered field is assembled using the precomputed Gdp tensor and
%     the dipole moments pvecs.
%   • This routine is typically called after solving the DDA system for p.
%
%--------------------------------------------------------------------------

function [Eobs,Hobs] = AJ_ComputeNetField(centers,Gdp,pvecs,x,y,z,Einc,...
    eps_back,fieldsIncluded,comp,textOutput)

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

%Evaluate incident plane wave at display coordinates:
switch Einc.type
    case 'PlaneWave'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_PlaneWave(coords,Einc,eps_back,comp);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_PlaneWave(coords,Einc,eps_back,comp);
        end
        case 'Dipoles'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_Dipoles(coords,Einc,eps_back,comp);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_Dipoles(coords,Einc,eps_back,comp);
        end    
    case 'Evanescent'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_Evanescent(coords,Einc,eps_back,comp);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_Evanescent(coords,Einc,eps_back,comp);
        end
    case 'SlabWaveguide'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_SlabWaveguide(coords,Einc,eps_back,comp);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_SlabWaveguide(coords,Einc,eps_back,comp);
        end
    case 'MATFile'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_MATFile(coords,Einc,eps_back,comp);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_MATFile(coords,Einc,eps_back,comp);
        end
    otherwise
        error('Unknown incident field type.');
end

Eobs = zeros(numr,numc,3);

if nargout > 1
    Hobs = zeros(numr,numc,3);
end

if strcmp(fieldsIncluded,'incident') || strcmp(fieldsIncluded,'all')
    %Contribution from incident field:    
    for rr=1:numr
        for cc=1:numc
            if isscalar(x) || isscalar(z)
                Eobs(rr,cc,1) = EincAtCoords((cc-1)*numr+rr,1);
                Eobs(rr,cc,2) = EincAtCoords((cc-1)*numr+rr,2);
                Eobs(rr,cc,3) = EincAtCoords((cc-1)*numr+rr,3);
                if nargout > 1
                    Hobs(rr,cc,1) = HincAtCoords((cc-1)*numr+rr,1);
                    Hobs(rr,cc,2) = HincAtCoords((cc-1)*numr+rr,2);
                    Hobs(rr,cc,3) = HincAtCoords((cc-1)*numr+rr,3);
                end
            else
                Eobs(rr,cc,1) = EincAtCoords((rr-1)*numc+cc,1);
                Eobs(rr,cc,2) = EincAtCoords((rr-1)*numc+cc,2);
                Eobs(rr,cc,3) = EincAtCoords((rr-1)*numc+cc,3);
                if nargout > 1
                    Hobs(rr,cc,1) = HincAtCoords((rr-1)*numc+cc,1);
                    Hobs(rr,cc,2) = HincAtCoords((rr-1)*numc+cc,2);
                    Hobs(rr,cc,3) = HincAtCoords((rr-1)*numc+cc,3);
                end
            end
        end
    end
end

if strcmp(fieldsIncluded,'scattered') || strcmp(fieldsIncluded,'all')
    %Add scattered fields:
    Edp = zeros(numParticles,numr,numc,3);
    Hdp = zeros(numParticles,numr,numc,3);
    if nargout == 1
        if ~strcmp(comp.ComputationalMethod,'Interpolation')
            parfor j=1:numParticles
                Edp(j,:,:,:) = AJ_DipoleFieldInPlane_Field(x,y,z,squeeze(Gdp(j,:,:,:,:)),pvecs(j,:),...
                        centers(j,:),Einc.lambda,eps_back,comp);
            end
        else
            for j=1:numParticles
                    Edp(j,:,:,:) = AJ_DipoleFieldInPlane_Field(x,y,z,squeeze(Gdp(j,:,:,:,:)),pvecs(j,:),...
                        centers(j,:), Einc.lambda,eps_back,comp);
            end
        end
    else
        if comp.solveDDAwithSub
            error('With substrate, cannot directly compute H-field.');
        else
            if ~strcmp(comp.ComputationalMethod,'Interpolation')
                parfor j=1:numParticles
                    [Edp_temp,Hdp_temp] = AJ_DipoleFieldInPlane_Field(x,y,z,squeeze(Gdp(j,:,:,:,:)),pvecs(j,:),...
                        centers(j,:),Einc.lambda,eps_back,comp);
                    Edp(j,:,:,:) = Edp_temp;
                    Hdp(j,:,:,:) = Hdp_temp;
                end
            else
                for j=1:numParticles
                    [Edp(j,:,:,:),Hdp(j,:,:,:)] = AJ_DipoleFieldInPlane_Field(x,y,z,squeeze(Gdp(j,:,:,:,:)),pvecs(j,:),...
                        centers(j,:),Einc.lambda,eps_back,comp);
                end
            end
        end
    end                                                                                                                                                                                                                                                                                                                                                                                                                                          

    
    for j=1:numParticles
        if nargout == 1
            Eobs = Eobs+squeeze(Edp(j,:,:,:));
        else
            Hobs = Hobs+squeeze(Hdp(j,:,:,:));
        end
    end
   
end
