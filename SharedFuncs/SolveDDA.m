%This function solves the discrete dipole approximation matrix problem.

%sub is a data structure with the elements:
% .exists: flag for whether or not the simulation includes a substrate
% .eps_waveguide
% .eps_sub
% .waveguide_height

%comp is a struct with these fields:
% .solveDDAwithSub is a flag for whether to calculate substrate reflections
%    when solving the DDA problem.
% .dxFactor is the number of points per wavelength to use in Greens func calc
% .minNumPoints is the minimum number of points to use in Greens func calc

function [pvecs,A] = SolveDDA(centers,alphas,Einc,lambda,eps_back,sub,comp)
c = 2.99792458e8; %m/s
omsqmu = (2*pi*c/lambda)^2 * 4*pi*1e-7 * 1; %omega^2 * mu0 * mu
k_back = 2*pi/lambda*sqrt(eps_back); %k (wavenumber)

numParticles = length(alphas);

%Reshape Einc values at dipoles into a single column vector
Einc_T = Einc.';
Einc_lin = Einc_T(:);
b = -Einc_lin/omsqmu; %b vector in Ax=b problem %minus sign should be here

%Construct coupled dipole matrix A
A = zeros(numParticles*3);
for j=1:numParticles
    %Fill in diagonal (j=k) element of A:
    Gjj = -1/(omsqmu*alphas(j)*eps_back) * eye(3); %minus sign should be here
    A((j-1)*3+1 : j*3, (j-1)*3+1 : j*3) = Gjj*alphas(j)*eps_back; 
    
    %Fill in off-diagonal elements of A:
    if comp.solveDDAwithSub %Use angular spectrum-based Greens functions
        for k=1:numParticles
            if k~=j
                Gjk_4D = GreensFuncWithSubstrate(centers(k,:),lambda,eps_back,...
                    sub, centers(j,1), centers(j,2), centers(j,3),comp);
                Gjk = squeeze(Gjk_4D);
                A((j-1)*3+1 : j*3, (k-1)*3+1 : k*3) = Gjk*alphas(k)*eps_back;
            end
        end
    else %No substrate to worry about -- all interactions are symmetric        
        for k=j+1:numParticles
            Rvec = centers(j,:)-centers(k,:);
            R = sqrt(sum(Rvec.^2));
            RR = [Rvec(1)^2,        Rvec(1)*Rvec(2),    Rvec(1)*Rvec(3);
                Rvec(1)*Rvec(2),    Rvec(2)^2,          Rvec(2)*Rvec(3);
                Rvec(1)*Rvec(3),    Rvec(2)*Rvec(3),    Rvec(3)^2];
            Gjk = exp(1i*k_back*R)/(4*pi*R) * ( (1 + (1i*k_back*R-1)/(k_back^2*R^2))*...
                eye(3) + (3-3*1i*k_back*R-k_back^2*R^2)/(k_back^2*R^2)*RR/R^2);

            A((j-1)*3+1 : j*3, (k-1)*3+1 : k*3) = Gjk*alphas(k)*eps_back;

            %also fill in the symmetric entry of A:
            A((k-1)*3+1 : k*3, (j-1)*3+1 : j*3) = Gjk*alphas(j)*eps_back;
        end
    end
end

%Solve Ax=b problem:
x = A\b; %x is electric field at each dipole location (discounting its own contribution)

%Compute dipole moments based on electric fields at each dipole
for k=1:numParticles
    pvecs_lin((k-1)*3+1 : k*3) = x((k-1)*3+1 : k*3) * alphas(k) * eps_back;
end

pvecs_T = reshape(pvecs_lin,[3,numParticles]);
pvecs = pvecs_T.';
