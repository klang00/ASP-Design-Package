%Out of x,y,z, one input must be scalar and the other two inputs should be
%vectors

% Einc is a struct describing the incindent light with fields:
%     amp: field amplitude
%     theta: polar angle (angle of incidence)
%     phi: azimuthal angle (from x-axis)
%     polarization: either 's' or 'p'
%     lambda: wavelength in meters
%     type: may be 'PlaneWave' or 'Evansecent' to specify type of incident
%           field

%comp is a struct with these fields:
% .solveDDAwithSub is a flag for whether to calculate substrate reflections
%    when solving the DDA problem.
% .dxFactor is the number of points per wavelength to use in Greens func calc
% .minNumPoints is the minimum number of points to use in Greens func calc

function [Eobs,Hobs] = ComputeNetField(centers,pvecs,x,y,z,Einc,...
    eps_back,sub,fieldsIncluded,textOutput,comp)

[numParticles,~] = size(centers);

numx = length(x);
numy = length(y);
numz = length(z);

if isscalar(x)
    X = x;
    numr = numz;
    numc = numy;
    [Y,Z] = meshgrid(y,z);
elseif isscalar(y)
    Y = y;
    numr = numx;
    numc = numz;
    [Z,X] = meshgrid(z,x);
elseif isscalar(z)
    Z = z;
    numr = numy;
    numc = numx;
    [X,Y] = meshgrid(x,y);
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
% tic
switch Einc.type
    case 'PlaneWave'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_PlaneWave(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_PlaneWave(coords,Einc,eps_back,sub);
        end
    case 'Gaussian'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_Gaussian(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_Gaussian(coords,Einc,eps_back,sub);
        end
    case 'Dipoles'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_Dipoles(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_Dipoles(coords,Einc,eps_back,sub);
        end    
    case 'Evanescent'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_Evanescent(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_Evanescent(coords,Einc,eps_back,sub);
        end
    case 'SlabWaveguide'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_SlabWaveguide(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_SlabWaveguide(coords,Einc,eps_back,sub);
        end
    case 'MATFile'
        if nargout == 1 %Only compute E-field
            EincAtCoords = IncidentField_MATFile(coords,Einc,eps_back,sub);
        else
            [EincAtCoords,HincAtCoords] = IncidentField_MATFile(coords,Einc,eps_back,sub);
        end
    otherwise
        error('Unknown incident field type.');
end
% if textOutput
%     fprintf('Evaluated incident field at display coordinates: %g s.\n',toc);
% end

%Convert coordinates to grid shape:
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
    if textOutput
        fprintf('%d dipoles, computing field from dipole %04d',numParticles,0);
    end
    for j=1:numParticles
        if nargout == 1
            Edp = DipoleFieldInPlane(pvecs(j,:),centers(j,:),...
                Einc.lambda,eps_back,sub,X,Y,Z,comp);
        else
            if sub.exists
                error('With substrate, cannot directly compute H-field.');
            else
                [Edp,Hdp] = DipoleFieldInPlane(pvecs(j,:),centers(j,:),...
                    Einc.lambda,eps_back,sub,X,Y,Z,comp);
                Hobs = Hobs + Hdp;
            end
        end
        Eobs = Eobs+Edp;
        if (mod(j,1)==0) && (textOutput)
            fprintf('\b\b\b\b%04d',j);
        end
    end
    if textOutput
        fprintf('\n');
    end
end