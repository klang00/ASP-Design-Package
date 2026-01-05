% INCIDENTFIELD_PLANEWAVE  Compute incident E and H fields at particle centers.
%
%   [EincAtParticles, HincAtParticles] = IncidentField_PlaneWave(centers, Einc, eps_back, sub)
%
%   Computes the complex electric and magnetic fields of a plane wave
%   evaluated at a set of coordinates given by center. Supports both
%   homogeneous backgrounds and a three‑layer substrate geometry
%   (superstrate → waveguide → substrate) with Fresnel reflections and
%   transmissions.
%
%   INPUTS:
%       centers     - N×3 array of particle center coordinates [x,y,z].
%
%       Einc        - Struct describing the incident plane wave:
%                       .amp           Field amplitude
%                       .lambda        Wavelength
%                       .theta         Polar angle (from +z axis)
%                       .phi           Azimuthal angle (from +x axis)
%                       .polarization  Either:
%                                        's' or 'p' (standard TE/TM), or
%                                        a 1×3 vector specifying linear polarization
%
%       eps_back    - Background permittivity (used when sub.exists == false).
%
%       sub         - Struct describing layered substrate:
%                       .exists            Boolean flag
%                       .eps_waveguide     Permittivity of middle layer
%                       .eps_sub           Permittivity of bottom layer
%                       .waveguide_height  Thickness of middle layer
%
%   OUTPUTS:
%       EincAtParticles  - N×3 array of electric field vectors at each center.
%       HincAtParticles  - N×3 array of magnetic field vectors (only computed
%                          if requested).
%
%   DESCRIPTION:
%       • Homogeneous medium:
%           Computes the plane‑wave propagation vector k and evaluates
%           E(r) = E0 * exp(i k·r) * polarization_vector.
%           Magnetic field is obtained from H = (1/η) (k̂ × E).
%
%       • Layered substrate:
%           Assumes incidence from the top region (z ≥ 0) with φ = 0.
%           Computes Fresnel reflection/transmission coefficients at each
%           interface and constructs the total field in:
%               - Region 1 (superstrate): incident + reflected waves
%               - Region 2 (waveguide): forward + backward guided components
%               - Region 3 (substrate): transmitted wave only
%           Handles both s‑ and p‑polarized illumination.
%
%   NOTES:
%       • Magnetic field is only computed when requested (nargout > 1).
%       • For layered media, φ ≠ 0 is not implemented.
%       • All fields are returned as complex phasors.
%
%   This function is part of the plane‑wave excitation utilities for
%   particle‑based scattering simulations.

function [EincAtParticles,HincAtParticles] = IncidentField_PlaneWave(centers,Einc,eps_back,sub)


% c = 2.99792458e8; %m/s
mu0 = 4*pi*1e-7; %N/A
mu = 1;
% omega = 2*pi*c/Einc.lambda;
eps0 = 8.854188e-12; %F/m

[numParticles,~] = size(centers);
EincAtParticles = zeros(numParticles,3);
if nargout > 1 %Also calculate magnetic field        
    HincAtParticles = zeros(numParticles,3);
end

if not(sub.exists)
    if length(Einc.polarization) == 3 %Assume linear polarization directly specified
        polvec = Einc.polarization;
    else
        switch Einc.polarization
            case 's'
                polvec = [-sin(Einc.phi),cos(Einc.phi),0];
            case 'p'
                polvec = [cos(Einc.phi)*cos(Einc.theta),...
                    sin(Einc.phi)*cos(Einc.theta), -sin(Einc.theta)];
            otherwise
                error('Unknown polarization state.');
        end
    end


    kwn = 2*pi/Einc.lambda * sqrt(eps_back);

    kvec = kwn * [sin(Einc.theta)*cos(Einc.phi), sin(Einc.theta)*sin(Einc.phi), ...
        cos(Einc.theta)];

    for j=1:numParticles
        rvec = centers(j,:);
        EincAtParticles(j,:) = Einc.amp * exp(1i * kvec * (rvec.')) * polvec;
    end

    if nargout > 1 %Also calculate magnetic field        
        for j=1:numParticles
%             HincAtParticles(j,:) = 1/(omega*mu0*mu) * ...
%                 cross(kvec, EincAtParticles(j,:));
            HincAtParticles(j,:)= sqrt(eps_back*eps0/mu0/mu) * ...
                cross(kvec/kwn, EincAtParticles(j,:));
        end
    end
    
else %Assume layered substrate with incident plane wave from top region
    if Einc.phi~=0
        error('Nonzero phi computations not yet implemented for layered media.');
    end
    
    eps1 = eps_back;
    eps2 = sub.eps_waveguide;
    eps3 = sub.eps_sub;
    d = sub.waveguide_height;
    
    k1 = 2*pi/Einc.lambda * sqrt(eps1);
    k2 = 2*pi/Einc.lambda * sqrt(eps2);
    k3 = 2*pi/Einc.lambda * sqrt(eps3);
    
    kx = k1 * sin(Einc.theta);
    
    kz1 = sqrt(k1^2-kx^2);
    kz2 = sqrt(k2^2-kx^2);
    kz3 = sqrt(k3^2-kx^2);
    
    %Reflection coefficients:
    rs12 = (kz1-kz2)./(kz1+kz2);
    rp12 = (eps2*kz1-eps1*kz2)./(eps2*kz1+eps1*kz2);
    rs23 = (kz2-kz3)./(kz2+kz3);
    rp23 = (eps3*kz2-eps2*kz3)./(eps3*kz2+eps2*kz3);
    ts12 = (2*kz1)./(kz1+kz2);
    ts23 = (2*kz2)./(kz2+kz3);
    tp12 = (2*eps2*kz1)./(eps1*kz2+eps2*kz1) * sqrt(eps1/eps2);
    tp23 = (2*eps3*kz2)./(eps3*kz2+eps2*kz3) * sqrt(eps2/eps3);
    
    rs = (rs12+rs23*exp(1i*2*kz2*d)) / (1+rs12*rs23*exp(1i*2*kz2*d));
    rp = (rp12+rp23*exp(1i*2*kz2*d)) / (1+rp12*rp23*exp(1i*2*kz2*d));
    
    ts = ts12*ts23*exp(1i*kz2*d) / (1+rs12*rs23*exp(1i*2*kz2*d));
    tp = tp12*tp23*exp(1i*kz2*d) / (1+rp12*rp23*exp(1i*2*kz2*d));
    
    for j=1:numParticles
        rvec = centers(j,:);
        if rvec(3) >= 0 %Top region, account for incident and reflected incident fields
            kvec_inc = [kx,0,-kz1];
            kvec_reflected = [kx,0,kz1];
            switch Einc.polarization
                case 's'
                    Eincident = [0, 1, 0] * Einc.amp * ...
                        exp(1i * kvec_inc * rvec.');
                    Ereflected = [0, 1, 0] * Einc.amp * ...
                        (rs * exp(1i * kvec_reflected * rvec.'));
%                     EincAtParticles(j,:) = [0, 1, 0] * Einc.amp * ...
%                         (exp(1i * kvec_inc * rvec.') + ...
%                         rs * exp(1i * kvec_reflected * rvec.'));
                case 'p'
                    Eincident =  [-cos(Einc.theta) * exp(1i * kvec_inc * rvec.'), ...
                        0,...
                        sin(Einc.theta) * exp(1i * kvec_inc * rvec.')] * Einc.amp;
                    Ereflected = [cos(Einc.theta) * rp * exp(1i * kvec_reflected * rvec.'), ...
                        0, ...
                        cos(Einc.theta) * rp * exp(1i * kvec_reflected * rvec.')] * Einc.amp;
%                     EincAtParticles(j,:) = [-cos(Einc.theta) * exp(1i * kvec_inc * rvec.') + ...
%                         cos(Einc.theta) * rp * exp(1i * kvec_reflected * rvec.'), ...
%                         0, ...
%                         sin(Einc.theta) * exp(1i * kvec_inc * rvec.') + ...
%                         cos(Einc.theta) * rp * exp(1i * kvec_reflected * rvec.')] * Einc.amp;
                otherwise
                    error('Unknown polarization state');
            end
            EincAtParticles(j,:) = Eincident + Ereflected;
            
            if nargout > 1 %Also calculate magnetic field        
                HincAtParticles(j,:)= sqrt(eps1*eps0/mu0/mu) * ...
                    (cross(kvec_inc/k1, Eincident) + ...
                    cross(kvec_reflected/k1, Ereflected));
            end
            
            
        elseif rvec(3) >= -d %Waveguide region
            kvec_inc = [kx,0,-kz2];
            kvec_reflected = [kx,0,kz2];
            switch Einc.polarization
                case 's'
                    Eincident = [0,1,0] * Einc.amp * ts12 / ...
                        (1+rs12*rs23*exp(1i*kz2*2*d)) * exp(1i*kvec_inc*rvec.');
                    Ereflected = [0,1,0] * Einc.amp * ts12 / ...
                        (1+rs12*rs23*exp(1i*kz2*2*d)) * rs23 * exp(1i*kvec_reflected*(rvec+[0,0,d]).');
%                     EincAtParticles(j,:) = [0,1,0] * Einc.amp * ts12 / ...
%                         (1+rs12*rs23*exp(1i*kz2*2*d)) * exp(1i*kx*rvec(1)) * ...
%                         (exp(1i*kz2*rvec(3)) - rs12*exp(-1i*kz2*rvec(3)));
                case 'p'
                    Eincident = [-kz2/k2,1,kx/k2] * Einc.amp * tp12 / ...
                        (1+rp12*rp23*exp(1i*kz2*2*d)) * exp(1i*kvec_inc*rvec.');
                    Ereflected = [-kz2/k2,1,kx/k2] * Einc.amp * tp12 / ...
                        (1+rp12*rp23*exp(1i*kz2*2*d)) * rp23 * exp(1i*kvec_reflected*(rvec+[0,0,d]).');
%                     EincAtParticles(j,:) = [-kz2/k2,1,kx/k2] * Einc.amp * tp12 / ...
%                         (1+rp12*rp23*exp(1i*kz2*2*d)) * exp(1i*kx*rvec(1)) * ...
%                         (exp(1i*kz2*rvec(3)) - rp12*exp(-1i*kz2*rvec(3)));
                otherwise
                    error('Unknown polarization state');
            end
            EincAtParticles(j,:) = Eincident + Ereflected;
            
            if nargout > 1 %Also calculate magnetic field        
                HincAtParticles(j,:)= sqrt(eps2*eps0/mu0/mu) * ...
                    (cross(kvec_inc/k2, Eincident) + ...
                    cross(kvec_reflected/k2, Ereflected));
            end
            
        else %Lower region
            kvec_tr = [kx,0,-kz3];
            switch Einc.polarization
                case 's'
                    EincAtParticles(j,:) = [0,1,0] * Einc.amp * ts * ...
                        exp(1i * kvec_tr * (rvec+[0,0,d]).');
                case 'p'
                    EincAtParticles(j,:) = [-kz3/k3,0,kx/k3] * Einc.amp * ...
                        tp * exp(1i * kvec_tr * (rvec+[0,0,d]).');
                otherwise
                    error('Unknown polarization state');
            end
            
            if nargout > 1 %Also calculate magnetic field        
                HincAtParticles(j,:)= sqrt(eps3*eps0/mu0/mu) * ...
                    cross(kvec_tr/k3, EincAtParticles(j,:));
            end
        end
    end
end