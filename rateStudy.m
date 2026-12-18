function result = rateStudy(M,rho,snrDB,kappas,N,seed,withFading)
%RATESTUDY One power ratio and constellation size. Each row of kappas
% specifies [kappa1 kappa2]. Output losses are integrated on the dB grid.
s = RandStream('mt19937ar','Seed',seed);
qam = alphabetPair(M,1,0,0,2);
[ref,err] = information(qam,0,snrDB,false,N,s);
ref = ref(1,:);
weights = (diff([snrDB(1) snrDB])+diff([snrDB snrDB(end)]))/2;
for k=1:size(kappas,1)
    [a,b,d,theta] = alphabetPair(M,rho,kappas(k,1),kappas(k,2));
    item = struct('M',M,'rho',rho,'kappa',kappas(k,:),'theta',theta, ...
        'distance',d,'snrDB',snrDB,'reference',ref,'N',N,'seed',seed);
    for f=0:double(withFading)
        [I,se] = information(a,b,snrDB,f,N,s);
        assert(all(isfinite(I),'all'),'Nonfinite information estimate.')
        item.I(:,:,f+1) = I;
        item.loss(:,f+1) = trapz(snrDB,ref-I,2);
        % Independent noise and symbol draws across SNR points.
        item.lossSE(:,f+1) = sqrt(sum(weights.^2.*(err(1,:).^2+se.^2),2));
    end
    result(k) = item; %#ok<AGROW>
    fprintf('M=%d rho=%g k=(%g,%g) theta=%.3f  ',M,rho,kappas(k,:),theta)
    fprintf(' %.3f',item.loss)
    fprintf('\n')
end
end
