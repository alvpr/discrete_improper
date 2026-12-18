function result = symbolErrors(N,seed)
%SYMBOLERRORS Figure 4. Each receiver observes the same transmitted pair
% through an independent realization of circular Gaussian noise, h_i = 1.
s = RandStream('mt19937ar','Seed',seed);
snrDB = 0:15;
M = 4;
rho = 1;
counts = zeros(4,numel(snrDB));
for scheme=1:2
    [a,b] = alphabetPair(M,rho,0,2-scheme);
    W = a.'+b;
    for k=1:numel(snrDB)
        X = 10^(snrDB(k)/20)*W(:).';
        for first=1:10000:N
            n = min(10000,N-first+1);
            tx = randi(s,M^2,n,1);
            for u=1:2
                y = X(tx).' + (randn(s,n,1)+1i*randn(s,n,1))/sqrt(2);
                [~,rx] = min(abs(y-X),[],2);
                % Eq. (2): compare only the intended row or column.
                [i,j] = ind2sub([M M],tx);
                [ih,jh] = ind2sub([M M],rx);
                if u==1, errors = nnz(ih~=i); else, errors = nnz(jh~=j); end
                row = 2*(scheme-1)+u;
                counts(row,k) = counts(row,k)+errors;
            end
        end
    end
end
result = struct('snrDB',snrDB,'N',N,'seed',seed,'errors',counts, ...
    'SER',counts/N,'labels',["SER_1 (a)" "SER_2 (a)" "SER_1 (b)" "SER_2 (b)"]);
end
