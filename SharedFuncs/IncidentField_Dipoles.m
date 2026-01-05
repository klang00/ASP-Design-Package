function [EincAtParticles,HincAtParticles] = IncidentField_Dipoles(centers,...
    Einc,eps_back,sub)

c = 2.99792458e8; %m/s
mu0 = 4*pi*1e-7; %N/A
mu = 1;
kwn = 2*pi/Einc.lambda * sqrt(eps_back); %Wavenumber
omsqmu = (2*pi*c/Einc.lambda)^2 * mu0 * mu; %omega^2 * mu0 * mu

[numParticles,~] = size(centers);
EincAtParticles = zeros(numParticles,3);
if nargout > 1 %Also calculate magnetic field
    error('H field calculation not yet implemented.');
    HincAtParticles = zeros(numParticles,3);
end

[nsrows,~] = size(Einc.objDipoleLocations);
numSources = nsrows;
dipoleMoments = zeros(numSources,3);



if not(sub.exists)
    if Einc.incoherent %Only find field from one source at a time
        dipoleMoment = Einc.amp * Einc.polarization.' * Einc.activationStates(Einc.activatedSource);

        for j=1:numParticles
            Rvec = centers(j,:) - Einc.objDipoleLocations(Einc.activatedSource,:);
            R = sqrt(sum(Rvec.^2));
            RR = [Rvec(1)^2,        Rvec(1)*Rvec(2),    Rvec(1)*Rvec(3);
                Rvec(1)*Rvec(2),    Rvec(2)^2,          Rvec(2)*Rvec(3);
                Rvec(1)*Rvec(3),    Rvec(2)*Rvec(3),    Rvec(3)^2];
            G = exp(1i*kwn*R)/(4*pi*R) * ( (1 + (1i*kwn*R-1)/(kwn^2*R^2))*...
                eye(3) + (3-3*1i*kwn*R-kwn^2*R^2)/(kwn^2*R^2)*RR/R^2);

            EincAtParticles(j,:) = EincAtParticles(j,:) + (omsqmu*G*dipoleMoment.').';
        end

    else  %For coherent systems, find field from all sources simultaneously
        for s=1:numSources
            dipoleMoments(s,:) = Einc.amp * Einc.polarization.' * Einc.activationStates(s);

            for j=1:numParticles
                Rvec = centers(j,:) - Einc.objDipoleLocations(s,:);
                R = sqrt(sum(Rvec.^2));
                RR = [Rvec(1)^2,        Rvec(1)*Rvec(2),    Rvec(1)*Rvec(3);
                    Rvec(1)*Rvec(2),    Rvec(2)^2,          Rvec(2)*Rvec(3);
                    Rvec(1)*Rvec(3),    Rvec(2)*Rvec(3),    Rvec(3)^2];
                G = exp(1i*kwn*R)/(4*pi*R) * ( (1 + (1i*kwn*R-1)/(kwn^2*R^2))*...
                    eye(3) + (3-3*1i*kwn*R-kwn^2*R^2)/(kwn^2*R^2)*RR/R^2);

                EincAtParticles(j,:) = EincAtParticles(j,:) + (omsqmu*G*dipoleMoments(s,:).').';
            end
        end
    end
    
else 
    %For compuations with substrate, adapt code from
    %IncidentField_PlaneWave.m
    error('Substrate calculations not yet implemented.');
end 