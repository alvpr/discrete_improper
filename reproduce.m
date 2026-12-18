function reproduce(target,N)
%REPRODUCE Recompute the letter's figures and numerical results.
% reproduce(), reproduce("figures"), reproduce(3), reproduce("tables").
arguments
    target (1,1) string {mustBeMember(target,["all","figures","tables","1","2","3","4"])} = "all"
    N (1,1) double {mustBeInteger,mustBeGreaterThan(N,1)} = 100000
end
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'results');
if ~isfolder(out), mkdir(out); end
tables = any(target==["all","tables"]);
figs = any(target==["all","figures"]) | (target==string(1:4));
if figs(1), drawFigure(1,[],out); end
if figs(2)
    [x1,x2,d,theta] = alphabetPair(4,.5,0,1);
    data = struct('x1',x1,'x2',x2,'distance',d,'angle',theta);
    save(fullfile(out,'Fig2.mat'),'data')
    drawFigure(2,data,out)
end
% Columns of cases are the two circularity coefficients.
cases = [0 1;0 0;1 1];
if figs(3) || tables
    r3 = rateStudy(16,.1,0:30,cases,N,887,true);
    if figs(3)
        data = figureThree(r3);
        save(fullfile(out,'Fig3.mat'),'data')
        drawFigure(3,data,out)
    end
end
if figs(4)
    data = symbolErrors(N,1884);
    save(fullfile(out,'Fig4.mat'),'data')
    drawFigure(4,data,out)
end
if tables
    r1 = rateStudy(4,1,0:20,[cases;0 .2;0 .8],N,885,true);
    r2 = rateStudy(4,.1,0:20,cases,N,886,true);
    r4 = rateStudy(16,1,0:30,cases,N,888,true);
    r5 = rateStudy(64,.1,0:35,cases,N,889,false);
    writeTables(r1,r2,r3,r4,r5,out)
end
end

function data = figureThree(r)
% Gaussian signaling comparison, user 1. The source rate_igs convention
% takes real nonnegative pseudovariances for both Gaussian inputs.
p1 = 10.^(r(1).snrDB/10);
p2 = r(1).rho*p1;
igs = @(k1,k2) .5*log2(((1+p1+p2).^2-(k1*p1+k2*p2).^2) ...
                     ./((1+p2).^2-(k2*p2).^2));
data.snrDB = r(1).snrDB;
data.N = r(1).N;
data.curves = [r(1).reference;r(1).I(:,:,1);r(3).I(:,:,1);igs(0,1);igs(1,1)];
data.labels = ["I_{ref}" "I_{1,(a)}" "I_{2,(a)}" "I_{1,(c)}" ...
               "I_{2,(c)}" "I_{1,gs(a)}" "I_{1,gs(c)}"];
data.loss = r(3).loss(1,1);
end

function writeTables(r1,r2,r3,r4,r5,out)
% Table II reuses the endpoints of the Table I sweep.
tableI = [r1(1:3) r4 r2 r3];
tableII = r1([2 4 5 1]);
example64 = r5;
save(fullfile(out,'rates.mat'),'tableI','tableII','example64')
exportRows(tableI,'TableI',out)
exportRows(tableII,'TableII',out)
exportRows(example64,'Example64',out)
end

function exportRows(items,name,out)
for k=1:numel(items)
    r = items(k);
    values = [r.M r.rho r.kappa r.theta r.distance r.loss(:).' r.lossSE(:).'];
    if k==1, rows = zeros(numel(items),numel(values)); end
    rows(k,:) = values;
end
headers = ["M" "p2_over_p1" "kappa1" "kappa2" "angle_deg" "d1" "d2" "L1G" "L2G"];
if size(r.loss,2)>1, headers = [headers "L1R" "L2R"]; end
headers = [headers "SE_"+headers(8:end)];
T = array2table(rows,'VariableNames',headers);
writetable(T,fullfile(out,[name '.csv']))
end
