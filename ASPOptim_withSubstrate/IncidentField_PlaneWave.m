%--------------------------------------------------------------------------
% IncidentField_PlaneWave
%
% Computes the incident electric and magnetic fields of a plane wave at a
% set of particle centers. Supports both free‑space illumination and
% illumination in the presence of a planar substrate, including reflected
% and transmitted components via Fresnel coefficients.
%
% INPUTS:
%   centers    - N×3 array of particle positions [x, y, z]
%   Einc       - Struct describing the incident plane wave:
%                   amp          → field amplitude
%                   lambda       → wavelength
%                   theta        → polar angle (from +z axis)
%                   phi          → azimuthal angle (from +x axis)
%                   polarization → 's' or 'p'
%                   FDTDglobalphase → global phase offset for consistency
%   eps_back   - Background permittivity
%   comp       - Struct containing computational parameters:
%                   comp.solveDDAwithSub → include substrate effects
%                   comp.eps             → substrate permittivity
%
% DESCRIPTION:
%   • Constructs the polarization vector (s or p) and the incident
%     wavevector k⃗ in the background medium.
%   • If a substrate is present (solveDDAwithSub = true):
%         – Computes kz in each medium and Fresnel reflection/transmission
%           coefficients for s and p polarizations.
%         – Evaluates the incident field at each particle as a coherent sum
%           of direct, reflected, or transmitted plane‑wave components,
%           depending on particle height z.
%   • If no substrate is present:
%         – Evaluates a single plane wave at each particle center.
%   • Optionally computes the magnetic field using
%         H = (1/η) (k̂ × E)
%     where η is the wave impedance of the background medium.
%
% OUTPUTS:
%   EincAtParticles - N×3 array of incident electric field vectors
%   HincAtParticles - N×3 array of incident magnetic field vectors
%                     (returned only if requested)
%
% NOTES:
%   • The function assumes time‑harmonic fields with exp(+i k·r) convention.
%   • For p‑polarized reflection, the sign flip in transverse components is
%     applied explicitly to match FDTD conventions.
%   • Transmission angle for p‑polarization is computed via Snell’s law.
%
%--------------------------------------------------------------------------
function [EincAtParticles,HincAtParticles] = IncidentField_PlaneWave(centers,Einc,eps_back,comp)

% Einc is a struct describing the incindent light with fields:
%     amp: field amplitude
%     lambda: wavelength
%     theta: polar angle (angle from z-axis, angle of incidence)
%     phi: azimuthal angle (from x-axis)
%     polarization: either 's' or 'p'

[numParticles,~] = size(centers);
EincAtParticles = zeros(numParticles,3);
if nargout > 1 %Also calculate magnetic field        
    HincAtParticles = zeros(numParticles,3);
end

switch Einc.polarization
    case 's'
        polvec = [-sin(Einc.phi),cos(Einc.phi),0]; %To have the same sign with FDTD
    case 'p'
        polvec = [-cos(Einc.phi)*cos(Einc.theta),...
            -sin(Einc.phi)*cos(Einc.theta),sin(Einc.theta)];
end

kwn = 2*pi/Einc.lambda * sqrt(eps_back);

kvec = kwn * [sin(Einc.theta)*cos(Einc.phi), sin(Einc.theta)*sin(Einc.phi), ...
    cos(Einc.theta)];

if comp.solveDDAwithSub
    eps_sub = comp.eps;
    kwn2 = 2*pi/Einc.lambda * sqrt(eps_sub);
    
    kz1inc = sqrt(kwn^2 - kvec(1)^2 - kvec(2)^2);
    kz2inc = sqrt(kwn2^2 - kvec(1)^2 - kvec(2)^2);
    
    kvec_ref = [kvec(1),kvec(2),-kvec(3)];
    kvec_tra = [kvec(1),kvec(2),-kz2inc]; 
    
    rspol = (kz1inc-kz2inc)/(kz1inc+kz2inc);
    rppol = (eps_sub*kz1inc-eps_back*kz2inc)/(eps_sub*kz1inc+eps_back*kz2inc);
    tspol = 2*kz1inc/(kz1inc + kz2inc);
    tppol = 2*eps_sub*kz1inc*sqrt(eps_back/eps_sub)/(eps_sub*kz1inc+eps_back*kz2inc);
    
    rsrc = [0,0,Einc.FDTDglobalphase];
    for j=1:numParticles
        rvec = centers(j,:);      
        if rvec(3)>=0 %Reflacted light
            switch Einc.polarization
            case 's'
                EincAtParticles(j,:) = exp(1i*kvec*(-rsrc).')*(Einc.amp*exp(1i*kvec*(rvec.'))*polvec+...
                                       Einc.amp*rspol*exp(1i*kvec_ref*(rvec.'))*polvec);
            case 'p'
                EincAtParticles(j,:) = exp(1i*kvec*(-rsrc).')*(Einc.amp*exp(1i*kvec*(rvec.'))*polvec+...
                                       Einc.amp*rppol*exp(1i*kvec_ref*(rvec.'))*polvec.*[-1,-1,1]);
            end
        else   %Transmitted light
            switch Einc.polarization
            case 's'
                EincAtParticles(j,:) = exp(1i*kvec*(-rsrc).')*Einc.amp*tspol*exp(1i*kvec_tra*(rvec.'))*polvec;
            case 'p'
                tra_theta = -asin(sqrt(eps_back)*sin(Einc.theta)/sqrt(eps_sub))+pi;  
                tra_plovec = [-cos(Einc.phi)*cos(tra_theta),-sin(Einc.phi)*cos(tra_theta),sin(tra_theta)];
                EincAtParticles(j,:) = exp(1i*kvec*(-rsrc).')*Einc.amp*tppol*exp(1i*kvec_tra*(rvec.'))*tra_plovec;
            end
        end  
    end
else %Without substrate
    rsrc = [0,0,Einc.FDTDglobalphase];
    for j=1:numParticles
        rvec = centers(j,:);
        EincAtParticles(j,:) = Einc.amp*exp(1i*kvec*((rvec-rsrc).'))*polvec;
    end
end

if nargout > 1 %Also calculate magnetic field        
    for j=1:numParticles
        HincAtParticles(j,:)= sqrt(eps_back*eps0/mu0/mu) * ...
            cross(kvec/kwn, EincAtParticles(j,:));
    end
end

end
