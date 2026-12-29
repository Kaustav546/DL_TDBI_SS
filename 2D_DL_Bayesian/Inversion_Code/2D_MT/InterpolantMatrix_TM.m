function CData = InterpolantMatrix_TM(M1, CData)
% Interpolant Matrix for computing ex, ey and hx, hy and hz from the efield
% for h matrices required transformatin is also performed. 
% Perform bi-linear interpolation ! taking precaustion if topography is
% present in the model
   
cyo = CData.MT.cord.y;  cyg = M1.y;   nobs = CData.MT.nobs;
czo = CData.MT.cord.z;

if strcmpi(CData.MT.elevation,'NoElevExist')
    znew = CData.MT.cord.z;
else
    znew = CData.MT.znew;
end

[indvec, cygH, czgH] = InterpolationIndexes(M1, CData);
% For identification of the resistivity cell from where we need to compute
% efield in the outinterp 
CData.irho = [indvec(:,1) indvec(:,3)];   

% =================================  TM Mode ==============================
N = 4*nobs;   p = zeros(N, 1);  q = p;   r = p;  s = 0;
% Total number of elements in a single line (M1.ny + 1)
for i = 1:nobs
    iy = indvec(i,1); iz = indvec(i,3);
    
    % in case station lies exactly on the z grid f1=0 & f2=0
    zf2 = (znew(i)-M1.zn(iz))/M1.cn(iz);  zf1 = 1-zf2;
    
    m1 = (iz-1)*(M1.ny+1) + (iy-1) + 1;            m2 = m1 + 1;
    yf2 = (cyo(i)-cyg(iy))/(cyg(iy+1)-cyg(iy));    yf1 = 1 - yf2;
    
    s = s+1;   p(s) = i;   q(s) = m1;    r(s) = zf1*yf1;
    s = s+1;   p(s) = i;   q(s) = m2;    r(s) = zf1*yf2;
    
    m1 = m1 + (M1.ny+1);    m2 = m1 + 1;
    s = s+1;   p(s) = i;   q(s) = m1;    r(s) = zf2*yf1;
    s = s+1;   p(s) = i;   q(s) = m2;    r(s) = zf2*yf2;
end

 % Simple Interpolation of efield at the desired site location
CData.MT.Th = sparse(p, q, r, nobs, (M1.ny+1)*(M1.nzn+1));    
clear p q r 
% ---------

p = zeros(N, 1);  q = p;   r = p;  s = 0;
for i = 1:nobs
    iy = indvec(i,1); iz = indvec(i,4);
    
    c1 = M1.cn(iz);   c2 = M1.cn(iz+1);
    wcomm = 1.0/((M1.y(iy+1)-M1.y(iy)) * (czgH(iz+1)-czgH(iz)));
    % Weights assigned
    w1 = wcomm * (M1.y(iy+1)-cyo(i))*(czgH(iz+1)-czo(i));
    w2 = wcomm * (M1.y(iy+1)-cyo(i))*(-czgH(iz)+czo(i));
    w3 = wcomm * (-M1.y(iy)+cyo(i))*(czgH(iz+1)-czo(i));
    w4 = wcomm * (-M1.y(iy)+cyo(i))*(-czgH(iz)+czo(i));

    m1 = (iz-1)*(M1.ny+1)+(iy-1)+1;   m2=m1+(M1.ny+1); m3=m2+(M1.ny+1);

    s = s+1;    p(s) = i;   q(s) = m1;    r(s) = -w1/c1;
    s = s+1;    p(s) = i;   q(s) = m2;    r(s) = w1/c1-w2/c2;
    s = s+1;    p(s) = i;   q(s) = m3;    r(s) = w2/c2;
    
    m1 = m1 + 1;   m2 = m2 + 1; m3 = m3 + 1;
    
    s = s+1;    p(s) = i;   q(s) = m1;    r(s) = -w3/c1;
    s = s+1;    p(s) = i;   q(s) = m2;    r(s) = w3/c1-w4/c2;
    s = s+1;    p(s) = i;   q(s) = m3;    r(s) = w4/c2;
end
CData.MT.The = sparse(p, q, r, nobs, (M1.ny+1)*(M1.nzn+1));   % From E to H transformation plus Interpolation Matrix
end

%%
function [indvec,  cygH, czgH] = InterpolationIndexes(M1, CData)
% find and stores the indexes of observation points wrt to grid points so
% that these can be used in designing Interpolation Matrix during
% modelling/inversion.

if strcmpi(CData.MT.elevation,'NoElevExist')
    znew = CData.MT.cord.z;
else
    znew = CData.MT.znew;
end

for i = 1:M1.ny
   cygH(i) = M1.y(i) + 0.5*(M1.y(i+1)-M1.y(i)); 
end
for i = 1:M1.nzn
   czgH(i) = M1.zn(i) + 0.5*(M1.zn(i+1)-M1.zn(i)); 
end
for i = 1:CData.MT.nobs
    for j = 1:M1.ny-1
        if(CData.MT.cord.y(i) >= M1.y(j) && CData.MT.cord.y(i) < M1.y(j+1))
            indvec(i, 1) = j;   % normal grids
        end
        if(CData.MT.cord.y(i) >= cygH(j) && CData.MT.cord.y(i) < cygH(j+1))
            indvec(i, 2) = j;    % staggered grids
        end
    end
end

for i = 1:CData.MT.nobs
    for j = 1:M1.nzn-1
        if(znew(i) >= M1.zn(j) && znew(i) < M1.zn(j+1))
            indvec(i, 3) = j;        % normal grids for z stations
        end
        if(znew(i) >= czgH(j) && znew(i) < czgH(j+1))
            indvec(i, 4) = j;        % staggered grids
        end
    end
end
end
%%