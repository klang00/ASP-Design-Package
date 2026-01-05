function maxval = PlotResults(x,y,z,Eobs,centers,diameters,...
    objDipoleLocations,xlab,ylab,titl,whatToPlot,fignum,hor,ver)

[numParticles,~] = size(centers);

if isscalar(x)
    X = x;
    hor = y;
    ver = z;    
    [Y,Z] = meshgrid(y,z);
elseif isscalar(y)
    Y = y;
    hor = z;
    ver = x;
    [Z,X] = meshgrid(z,x);
elseif isscalar(z)
    Z = z;
    hor = x;
    ver = y;
    [X,Y] = meshgrid(x,y);
else
    X = x;
    Y = y;
    Z = z;
end

[~,~,numPols] = size(Eobs);

if numPols == 3 %This is a well-behaved E-field
    % Zero field inside of particles
    % fprintf('%d particles, zeroing field within particle %04d',numParticles,0);
    % for j=1:numParticles
    %     for xpt = 1:length(x)
    %         for ypt = 1:length(y)
    %             if ((x(xpt)-centers(j,1))^2 + (y(ypt)-centers(j,2))^2 + (0-centers(j,3))^2) < (partDia/2)^2
    %                 Eobs(xpt,ypt,:) = NaN;
    %             end
    %         end
    %     end
    %     
    %     if mod(j,10)==0
    %         fprintf('\b\b\b\b%04d',j);
    %     end
    % end
    % fprintf('\n');
    fprintf('%d particles, zeroing field within particle %05d',numParticles,0);
    for j=1:numParticles
    %     if (Y-centers(j,2))^2 < (partDia/2)^2
    %         disp(' ');
    %     end
        for pol=1:3
            temp = Eobs(:,:,pol);
            temp(((X-centers(j,1)).^2 + (Y-centers(j,2)).^2 + (Z-centers(j,3)).^2) < (diameters{j}(end)/2)^2) = NaN;
            Eobs(:,:,pol) = temp;
        end    
        if mod(j,10)==0
            fprintf('\b\b\b\b\b%05d',j);
        end
    end
    fprintf('\n');

    switch whatToPlot
        case 'Intensity'
%             out = sum(abs(Eobs).^2,3);
            out = sum(Eobs .* conj(Eobs),3);
        case 'LogIntensity'
%             out = log10(sum(abs(Eobs).^2,3));
            out = log10(sum(Eobs .* conj(Eobs),3));
        case 'Magnitude'
    %         out = sqrt(sum(abs(Eobs).^2,3));
%             out = sqrt(Eobs(:,:,1).*conj(Eobs(:,:,1)) + ...
%                 Eobs(:,:,2).*conj(Eobs(:,:,2)) + ...
%                 Eobs(:,:,3).*conj(Eobs(:,:,3)));
            out = sqrt(sum(Eobs .* conj(Eobs), 3));
        case 'LogMagnitude'
            out = log10(sqrt(sum(Eobs .* conj(Eobs), 3)));
        case 'RealEx'
            out = real(Eobs(:,:,1));
        case 'RealEy'
            out = real(Eobs(:,:,2));
        case 'RealEz'
            out = real(Eobs(:,:,3));
    end
else %Assume this is a scalar field (like intensity instead of electric field
    % Zero field inside of particles
    fprintf('%d particles, zeroing field within particle %05d',numParticles,0);
    for j=1:numParticles
            Eobs(((X-centers(j,1)).^2 + (Y-centers(j,2)).^2 + (Z-centers(j,3)).^2) < (diameters{j}(end)/2)^2) = NaN;
        if mod(j,10)==0
            fprintf('\b\b\b\b\b%05d',j);
        end
    end
    fprintf('\n');

    switch whatToPlot
        case 'Intensity'
            out = Eobs;
        case 'LogIntensity'
            out = log10(Eobs);
        case 'Magnitude'
            out = Eobs;
    end
end

maxval = nanmax(nanmax(out));

if not(isfinite(fignum))
    figure;
else
    figure(fignum);
end
if isscalar(y)
    imagesc(ver*1e6,hor*1e6,out.');
else
    imagesc(hor*1e6,ver*1e6,out);
end

% axis equal;
% axis tight;
% if isscalar(y)
%     set(gca,'YDir','reverse');
% else
    set(gca,'YDir','normal');
% end
colorbar;
% caxis([29,33]); %29,34
% caxis([1e63,1e64]);
xlabel(xlab);
ylabel(ylab);
title(titl);
hold on;



% theta = linspace(0,2*pi);
% 
% for j=1:numParticles
%     plottingRad = abs(real((0-centers(j,3)) / tan(asin(abs(0-centers(j,3))/(partDia/2)))));
%     plot(centers(j,1) + plottingRad*cos(theta),...
%         centers(j,2) + plottingRad*sin(theta), 'w');
% end
% 

% if isscalar(z)
%     plot(objDipoleLocations,zeros(1,length(objDipoleLocations)),'xw');
% end

hold off;

