% AdjointGradient_ASP_PositionVary computes the gradient of the objective function
% for a scattering optimization problem using the adjoint method.
%
% This routine implements the adjoint-field formalism to efficiently
% evaluate sensitivities of the cost function with respect to sphere
% positions or other design variables. It avoids brute-force finite
% differences by solving an adjoint problem for each incidence angle.
%
% Inputs:
%   Einc             - Struct describing the incident field (type, wavelength,
%                      theta/phi ranges, etc.).
%   centers          - Nx3 array of sphere center coordinates (meters).
%   alphas           - Vector of polarizabilities for each sphere.
%   EincAtParticles  - Precomputed incident fields at particle positions.
%   pvecs            - Dipole moment vectors for each incidence angle.
%   Zmatrix          - Interaction matrix relating dipole responses.
%   eps_back         - Background permittivity.
%   sub              - Substrate configuration (must be empty; not yet supported).
%   N                - Number of spheres.
%   whatIsVariable   - String specifying optimization variable type
%                      (e.g., '3DFixedDiameter').
%   comp             - Computational settings/flags.
%   activeX,activeY,activeZ - Coordinates defining the active observation region.
%   activePower      - Measured or simulated power at active region.
%   desiredPowers    - Target power distribution for optimization.
%   costScalingFactor- Scaling factor applied to the cost function.
%
% Output:
%   gradfOut         - Gradient vector of the cost function with respect to
%                      the chosen optimization variables.
%
%
% Notes:
%   - Based on equations from the Overleaf Adjoint Method derivation (referenced
%     inline in the code).
%   - Currently limited to plane-wave excitation, single phi, and no substrate.
%   - Provides a scalable way to compute gradients for large particle systems
%     without resorting to finite-difference perturbations.
function gradfOut = AdjointGradient_ASP_PositionVary(Einc,centers,alphas,EincAtParticles,...
    pvecs,Zmatrix,eps_back,sub,N,whatIsVariable,comp,...
    activeX,activeY,activeZ,activePower,desiredPowers,costScalingFactor)
%Constants:
mu = 1;
mu0 = 4*pi*1e-7; %m kg s^-2 A^-2
omega = 2*pi*299792458/Einc.lambda;

if not(strcmp(Einc.type, 'PlaneWave'))
    error('Adjoint method not yet implemented for this type of incident field.');
end
if length(Einc.phiRange) > 1
    error('Adjoint method not yet implemented for a range of phi.');
end
if sub.exists
    error('Adjoint method not yet implemented for a substrate.');
end

A = length(Einc.thetaRange);
%For performance improvement:
reshapedPvecs = shiftdim(pvecs,3); %order is now [direction,theta,phi,dipole]

%% Set up and solve adjoint problem:
%Pixel active area:
[X,Y] = meshgrid(activeX,activeY);
if isscalar(activeX)
    dOmega = (Einc.lambda/sqrt(eps_back) / 8)^2; %For debugging purposes with a single point
else
    dOmega = (activeX(2)-activeX(1))*(activeY(2)-activeY(1));
end

%Compute electric and magnetic field partial derivatives:
dEa_dEprimea = zeros(length(activeY),length(activeX),3,3,N);
dHastar_dEprimea = zeros(length(activeY),length(activeX),3,3,N);
for k = 1:N
    [G,DelCrossG] = GreensFuncNoSub(centers(k,:),Einc.lambda,eps_back,X,Y,activeZ);
    dEa_dEprimea(:,:,:,:,k) = omega^2*mu0*mu*eps_back*alphas(k) * G; %Eq. 27 from Overleaf Adjoint Meth.
    dHastar_dEprimea(:,:,:,:,k) = 1i*omega*eps_back*conj(alphas(k))*...
        conj(DelCrossG); %Eq. 30 from Overleaf Adjoint Meth.
end
dEa_dEprimeprimea = 1i*dEa_dEprimea;
dHastar_dEprimeprimea = dHastar_dEprimea/1i;

%Compute adjoint RHS for each incidence angle:
Ea = zeros(length(activeY),length(activeX),3,A);
Ha = zeros(length(activeY),length(activeX),3,A);
Ihat = zeros(N,3,A);
thetaRange = Einc.thetaRange;
for a = 1:A
    Eincn = Einc;
    df_dIprimeai = zeros(N,3,1);
    df_dIprimeprimeai = zeros(N,3,1);
    Ean = zeros(length(activeY),length(activeX),3);
    Han = zeros(length(activeY),length(activeX),3);

    %Make sure theta in range [0,pi], recast if necessary
    %Note: change 1 index on phiRange() when implementing phi range
    [Eincn.phi, Eincn.theta] = RegularizePhiAndTheta(Eincn.phiRange(1),...
        thetaRange(a));
    
    %Compute fields across the active area for each angle of incidence:
    fieldsToCompute = 'all';
    [Ean(:,:,:),Han(:,:,:)] = ComputeNetField(centers,shiftdim(pvecs(a,1,:,:),2),...
        activeX,activeY,activeZ,Eincn,eps_back,sub,fieldsToCompute,false,comp);
    %Replace above 1 index with phi for phi range
        
    for k = 1:N
        for v = 1:3
            %for loops over x and y:
            realPIntZ = real( dEa_dEprimea(:,:,1,v,k).*conj(Han(:,:,2)) - ...
                dEa_dEprimea(:,:,2,v,k).*conj(Han(:,:,1)) + ...
                Ean(:,:,1).*dHastar_dEprimea(:,:,2,v,k) - ...
                Ean(:,:,2).*dHastar_dEprimea(:,:,1,v,k) ); %Eqs. 16 & 22 & 27 of Overleaf Adj. Meth.
            df_dIprimeai(k,v,1) = 2/A * ...
                (activePower(1,a) - desiredPowers(a)) * ...
                (-dOmega/2 * sum(realPIntZ,'all')); %Eq. 15 of Overleaf Adj. Meth.
            %Replace above 1 index with phi for phi range
            
            realPPIntZ = real( dEa_dEprimeprimea(:,:,1,v,k).*conj(Han(:,:,2)) - ...
                dEa_dEprimeprimea(:,:,2,v,k).*conj(Han(:,:,1)) + ...
                Ean(:,:,1).*dHastar_dEprimeprimea(:,:,2,v,k) - ...
                Ean(:,:,2).*dHastar_dEprimeprimea(:,:,1,v,k) ); %Eqs. 17 & 23 & 28 of Overleaf Adj. Meth.
            df_dIprimeprimeai(k,v,1) = 2/A * ...
                (activePower(1,a) - desiredPowers(a)) * ...
                (-dOmega/2 * sum(realPPIntZ,'all'));
            %Replace above 1 index with phi for phi range
        end                
    end
    
    gradIprimef = df_dIprimeai(:,:,1).';
    gradIprimef = gradIprimef(:);
    gradIprimeprimef = df_dIprimeprimeai(:,:,1).';
    gradIprimeprimef = gradIprimeprimef(:);
    
    ZmatrixT = Zmatrix.';
    
    Ilin = ZmatrixT \ (gradIprimef - 1i * gradIprimeprimef); %Eq. 14 of Overleaf Adj. Meth
    Ihat(:,:,a) = reshape(Ilin,[3,N]).';

    Ea(:,:,:,a) = Ean;
    Ha(:,:,:,a) = Han;
end


%% Compute the other terms in grad f:
switch whatIsVariable
    case '3DFixedDiameter'
        kwn = 2*pi/Einc.lambda * sqrt(eps_back); %Incident light wavenumber
        
        %Calculate Jacobian based on V terms:
        DV = zeros(3,3,N,A);
        for a = 1:A            
            %Make sure theta in range [0,pi], recast if necessary
            %Note: change 1 index on phiRange() when implementing phi range
            [Einc.phi, Einc.theta] = RegularizePhiAndTheta(Einc.phiRange(1),...
                Einc.thetaRange(a));
            
            %Calculate incident light wavevector            
            kvecaT = kwn * [sin(Einc.theta)*cos(Einc.phi), sin(Einc.theta)*sin(Einc.phi), ...
                cos(Einc.theta)];
            
            %Calculate the elements of grad V (forcing function):
            for k = 1:N
                DV(:,:,k,a) = -1i/(omega^2*mu0*mu*eps_back) * ...
                    squeeze(EincAtParticles(a,1,k,:)) * kvecaT; %Eq. 44 of Overleaf Adj. Meth MISSING PHASOR?
                %Note the 1 index for EincAtParticles can be substituted
                %for a phi index later, when implemented for phi range
            end
        end
        
        %Calculate Jacobian based on ZIbar terms:
        dGpk_druw = zeros(3,3,N,N,3);
        for p=1:N
            for k=1:N
                if k~=p
                    Rvec = centers(p,:) - centers(k,:);

                    R = sqrt(sum(Rvec.^2));
                    RR = [Rvec(1)^2, Rvec(1)*Rvec(2), Rvec(1)*Rvec(3); 
                        Rvec(2)*Rvec(1), Rvec(2)^2, Rvec(2)*Rvec(3); 
                        Rvec(3)*Rvec(1), Rvec(3)*Rvec(2), Rvec(3)^2];

                    %Terms in Eq. 53 of Overleaf Adj. Meth:
                    prefactor = exp(1i*kwn*R)/(4*pi*kwn^2*R^4);
                    term1 = (1i*kwn^3*R^3-2*kwn^2*R^2-3i*kwn*R+3)*eye(3) - ...
                        (1i*kwn^3*R^3-6*kwn^2*R^2-15i*kwn*R+15)*RR/R^2;
                    term2 = (3-3i*kwn*R-kwn^2*R^2)/R;
                    for w = 1:3
                        dR_drpw = Rvec(w)/R; %Eq. 54 of Overleaf Adj. Meth
                        switch w %Eq. 55 of Overleaf Adj. Meth.
                            case 1
                                dRR_drpw = [2*Rvec(1), Rvec(2), Rvec(3); 
                                            Rvec(2), 0, 0; 
                                            Rvec(3), 0, 0];
                            case 2
                                dRR_drpw = [0,Rvec(1),0; 
                                            Rvec(1), 2*Rvec(2), Rvec(3); 
                                            0, Rvec(3), 0];
                            case 3
                                dRR_drpw = [0,0,Rvec(1); 
                                            0,0,Rvec(2); 
                                            Rvec(1),Rvec(2),2*Rvec(3)];
                        end
                        dGpk_druw(:,:,p,k,w) = prefactor * ...
                            (dR_drpw*term1 +dRR_drpw*term2); %Eq. 53 of Overleaf Adj. Meth.
                        %if u==p, the above equation is good. if u==k, then
                        %the sign needs to be flipped
                    end
                end
            end
        end
        dGpk_druwTranspose = permute(dGpk_druw,[2,1,3,4,5]);
            
        JacZIbar = zeros(3,3,N,N,A);    
        for a = 1:A
            for c=1:N
                dipoleMomentForDipoleC = reshapedPvecs(:,a,1,c);
                for r=1:N
                    for w=1:3
                        if c == r                                                             
                            %Eq. 49 of Overleaf Adj. Meth:
                            JacZIbar(:,w,r,c,a) = 1/eps_back * ...
                                [sum(dGpk_druwTranspose(:,1,r,:,w) .* ...
                                reshapedPvecs(:,a,1,:), [1,4]);
                                sum(dGpk_druwTranspose(:,2,r,:,w) .* ...
                                reshapedPvecs(:,a,1,:), [1,4]);
                                sum(dGpk_druwTranspose(:,3,r,:,w) .* ...
                                reshapedPvecs(:,a,1,:), [1,4])];
                        else %off-diagonal terms
                            %Minus sign because u = k rather than u = p
                            JacZIbar(:,w,r,c,a) = -dGpk_druw(:,:,r,c,w) * ...
                                dipoleMomentForDipoleC/eps_back; %Eq. 49 of Overleaf Adj. Meth
                        end
                    end
                end
            end
        end
        
        
        %Build full-size matrices (see Overleaf Adj. Meth. between eqs 40-41, 43 and 45):
        IhatFullT = zeros(1,3*N*A);
        JacVFull = zeros(3*N*A, 3*N);
        JacZIbarFull = zeros(3*N*A, 3*N);
        
        for a = 1:A
            Ihat3byN = Ihat(:,:,a).';
            IhatFullT(1,((a-1)*3*N+1):(a*3*N)) = Ihat3byN(:).';

            for r=1:N
                JacVFull(((a-1)*3*N + (r-1)*3 + 1) : ...
                    ((a-1)*3*N + 3*r), ((r-1)*3 + 1) : (3*r) ) = ...
                    DV(:,:,r,a);
            end
            
            for r=1:N
                for c=1:N
                    for w=1:3
                        JacZIbarFull(((a-1)*3*N + (r-1)*3 + 1) : ...
                            ((a-1)*3*N + 3*r), (c-1)*3 + w) = JacZIbar(:,w,r,c,a);
                    end
                end
            end
        end
        
        %Calculate explicit gradient term:
        dGOmegau_druw = zeros(3,3,length(activeY),length(activeX),N,A,3);
        dGStarOmegau_druw = zeros(3,3,length(activeY),length(activeX),N,A,3);
        dEa_druw = zeros(3,length(activeY),length(activeX),N,A,3);
        dHastar_druw = zeros(3,length(activeY),length(activeX),N,A,3);
%         dPa_druw = zeros(N,A,3);
        gradef = zeros(1,3*N);
        for a = 1:A
            for u = 1:N
                dipoleMoment = shiftdim(pvecs(a,1,u,:),3);
                dipoleMomentStar = conj(dipoleMoment);
                %Note the 1 index for pvecs can be substituted
                %for a phi index later, when implemented for phi range
                for x = 1:length(activeX)
                    for y = 1:length(activeY)
                        Rvec = [activeX(x), activeY(y), activeZ]...
                            - centers(u,:);
                        R = sqrt(sum(Rvec.^2));
                        
                        %For E-field terms:
                        RR = [Rvec(1)^2, Rvec(1)*Rvec(2), Rvec(1)*Rvec(3); 
                            Rvec(2)*Rvec(1), Rvec(2)^2, Rvec(2)*Rvec(3); 
                            Rvec(3)*Rvec(1) Rvec(3)*Rvec(2) Rvec(3)^2];

                        %Terms in Overleaf Adj. Meth. Eq. 53:
                        prefactor = exp(1i*kwn*R)/(4*pi*kwn^2*R^4);
                        term1 = (1i*kwn^3*R^3-2*kwn^2*R^2-3i*kwn*R+3)*eye(3) - ...
                            (1i*kwn^3*R^3-6*kwn^2*R^2-15i*kwn*R+15)*RR/R^2;
                        term2 = (3-3i*kwn*R-kwn^2*R^2)/R;

                        %For H-field terms in Overleaf Adj. Meth. Eq. 60 (coming from Eq. 21):
                        RcrossI = [0, -Rvec(3), Rvec(2);
                                   Rvec(3), 0, -Rvec(1);
                                   -Rvec(2), Rvec(1), 0];
                        for w = 1:3
                            dR_drpw = Rvec(w)/R; %Overleaf Adj. Meth. Eq. 54
                            switch w %Overleaf Adj. Meth Eqs. 55 & 61:
                                case 1
                                    dRR_drpw = [2*Rvec(1), Rvec(2), Rvec(3); 
                                                Rvec(2), 0, 0; 
                                                Rvec(3), 0, 0];
                                    dRCrossI_druw = [0,0,0;
                                                     0,0,1;
                                                     0,-1,0];
                                case 2
                                    dRR_drpw = [0,Rvec(1),0; 
                                                Rvec(1), 2*Rvec(2), Rvec(3); 
                                                0, Rvec(3), 0];
                                    dRCrossI_druw = [0,0,-1;
                                                    0,0,0;
                                                    1,0,0];
                                case 3
                                    dRR_drpw = [0,0,Rvec(1); 
                                                0,0,Rvec(2); 
                                                Rvec(1),Rvec(2),2*Rvec(3)];
                                    dRCrossI_druw = [0,1,0;
                                                     -1,0,0;
                                                     0,0,0];
                            end
                            %negative sign because this is like u==k rather
                            %than u=p
                            dGOmegau_druw(:,:,y,x,u,a,w) = -prefactor * ...
                                (dR_drpw*term1 +dRR_drpw*term2); %Overleaf Adj. Meth. Eq. 53
                            dGStarOmegau_druw(:,:,y,x,u,a,w) = ...
                                exp(-1i*kwn*R)/(4*pi*R^3) * ( -Rvec(w)*...
                                (-kwn^2*R^2+3i*kwn*R+3)/R^2*RcrossI - ...
                                (1+1i*kwn*R)*dRCrossI_druw ); %Overleaf Adj. Meth. Eq. 60
                            
                            dEa_druw(:,y,x,u,a,w) = omega^2*mu0*mu* ...
                                dGOmegau_druw(:,:,y,x,u,a,w)*dipoleMoment; %Overleaf Adj. Meth. Eq. 58
                            
                            dHastar_druw(:,y,x,u,a,w) = 1i*omega*...
                                dGStarOmegau_druw(:,:,y,x,u,a,w) * ...
                                dipoleMomentStar; %Overleaf Adj. Meth. Eq. 59
                            
                        end
                    end
                end
                for w=1:3
%                     %Note the 1 index for activePower can be substituted
%                     %for a phi index later, when implemented for phi range

                    %Following code should be more efficient than the previous
                    %calculation inside the x and y for loops:
                    realIntZ = real( shiftdim(dEa_druw(1,:,:,u,a,w),1).*conj(Ha(:,:,2,a)) - ...
                        shiftdim(dEa_druw(2,:,:,u,a,w),1).*conj(Ha(:,:,1,a)) + ...
                        Ea(:,:,1,a).*shiftdim(dHastar_druw(2,:,:,u,a,w),1) - ...
                        Ea(:,:,2,a).*shiftdim(dHastar_druw(1,:,:,u,a,w),1) ); %Overleaf Adj. Meth. Eq. 57
                    gradef(3*(u-1)+w) = gradef(3*(u-1)+w) + 2/A*...
                        (activePower(1,a) - desiredPowers(a))*...
                        (-dOmega/2 * sum(realIntZ,'all'));  %Overleaf Adj. Meth. Eqs. 56 & 57
                    %Note the 1 index for activePower can be substituted
                    %for a phi index later, when implemented for phi range
                end
            end
        end
        
        gradf = gradef + real(IhatFullT * (JacVFull - JacZIbarFull)); %Overleaf Adj. Meth. Eq. 32
        
        %Transpose and rescale to cost per um of particle displacement rather than cost per m
        gradf = gradf.'*costScalingFactor*1e-9;
        
        %Repack into optimization format: all x coords, then all y-coords, etc.
        gradfOut = zeros(3*N,1);
        gradfOut(1:N) = gradf(1:3:3*N-2);
        gradfOut(N+1:2*N) = gradf(2:3:3*N-1);
        gradfOut(2*N+1:3*N) = gradf(3:3:3*N);
        
    otherwise
        error('Adjoint method not yet implemented for this set of varaiable params.');
end

end
