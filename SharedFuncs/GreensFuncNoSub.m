function [G,DelCrossG] = GreensFuncNoSub(r0,lambda,eps_back,X,Y,Z)
%See section 8.3.1 in PNO for derivation of these expressions
mu = 1;
k = 2*pi*sqrt(eps_back*mu)/lambda;

if isscalar(Z)
    [numr,numc] = size(X);
elseif isscalar(X)
    [numr,numc] = size(Y);
elseif isscalar(Y)
    [numr,numc] = size(X);
else
    error('At least one of X,Y,Z must be a scalar.');
end

G = zeros(numr,numc,3,3);

Rx = X-r0(1);
Ry = Y-r0(2);
Rz = Z-r0(3);

R = sqrt(Rx.^2 + Ry.^2 + Rz.^2);

Gfact1 = exp(1i*k*R) ./ (4*pi*R);
Gfact2 = (1+ (1i*k*R-1)./(k^2*R.^2));
Gfact3 = (3-3*1i*k*R-k^2.*R.^2)./(k^2*R.^4);

G(:,:,1,1) = Gfact1.*(Gfact2 + Gfact3.*Rx.^2);
G(:,:,1,2) = Gfact1.*(0 + Gfact3.*Rx.*Ry);
G(:,:,1,3) = Gfact1.*(0 + Gfact3.*Rx.*Rz);
G(:,:,2,1) = G(:,:,1,2);
G(:,:,2,2) = Gfact1.*(Gfact2 + Gfact3.*Ry.^2);
G(:,:,2,3) = Gfact1.*(0 + Gfact3.*Ry.*Rz);
G(:,:,3,1) = G(:,:,1,3);
G(:,:,3,2) = G(:,:,2,3);
G(:,:,3,3) = Gfact1.*(Gfact2 + Gfact3.*Rz.^2);

if nargout > 1
    DelCrossG = zeros(numr,numc,3,3);
    
    DelCrossG_prefactor = exp(1i*k*R)./(4*pi*R).*(k./R).*...
        (1i-(1./(k*R))); %Eqn 8.57 from PNO

    DelCrossG(:,:,1,2) = -DelCrossG_prefactor.*Rz;
    DelCrossG(:,:,1,3) = DelCrossG_prefactor.*Ry;
    DelCrossG(:,:,2,1) = DelCrossG_prefactor.*Rz;
    DelCrossG(:,:,2,3) = -DelCrossG_prefactor.*Rx;
    DelCrossG(:,:,3,1) = -DelCrossG_prefactor.*Ry;
    DelCrossG(:,:,3,2) = DelCrossG_prefactor.*Rx;   
end

end

