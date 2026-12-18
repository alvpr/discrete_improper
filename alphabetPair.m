function [x1,x2,d,theta] = alphabetPair(M,rho,k1,k2,nAngles)
%ALPHABETPAIR Unit reference power p1=1, power ratio rho=p2/p1.
% theta (degrees) is the bearing of the first rotated point modulo 90.
arguments
    M (1,1) double {mustBeMember(M,[4 16 64])}
    rho (1,1) double {mustBePositive}
    k1 (1,1) double {mustBeMember(k1,[0 1])}
    k2 (1,1) double {mustBeInRange(k2,0,1)}
    nAngles (1,1) double {mustBeInteger,mustBeGreaterThan(nAngles,1)} = 1000
end
pam = @(m) (1-m:2:m-1)/sqrt((m^2-1)/3);
a = pam(sqrt(M));
qam = reshape(a.'+1i*a,1,[])/sqrt(2);
if k1==1
    assert(k2==1,'Case (c) requires two PAM alphabets.')
    x1 = pam(M);
    x2 = 1i*sqrt(rho)*pam(M);
    theta = 90;
    d = diff(x1(1:2))*[1 sqrt(rho)];
    return
end
x1 = qam;
if k2==1
    % The maximally improper WLT is PAM up to a rotation and permutation.
    u = pam(M);
elseif k2==0
    u = qam;
else
    assert(M==4,'The intermediate circularity sweep is for QPSK.')
    q = [1+1i 1-1i -1-1i -1+1i]/sqrt(2);
    phi = pi/2;
    if k2>0.5
        phi = acos((2*sqrt(5*k2^2-1)-1)/(5*k2));
    end
    b = sqrt(1-k2^2);
    u = sqrt((1+b)/2)*q + exp(1i*phi)*sqrt((1-b)/2)*conj(q);
end
u = sqrt(rho)*u*exp(-1i*angle(u(1)));
% Group pairs by their nonzero displacement. If both symbols change,
% the same separation contributes to both user-specific minima.
A = differences(x1);
B = differences(u);
angles = linspace(0,90,nAngles);
joint = zeros(1,nAngles);
for k=1:nAngles
    joint(k) = min(abs(A + B.'*exp(1i*deg2rad(angles(k)))),[],'all');
end
distances = [min(min(abs(A)),joint);min(min(abs(B)),joint)];
score = prod(distances,1);
idx = find(score>=max(score)-1e-12,1);
theta = angles(idx);
x2 = u*exp(1i*deg2rad(theta));
d = distances(:,idx).';
end

function v = differences(x)
v = unique(round(x-x.',13));
v(v==0) = [];
end
