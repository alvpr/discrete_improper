function [I,se] = information(x1,x2,snrDB,fading,N,stream)
%INFORMATION Monte Carlo I(X_i;Y_i) with perfect receiver CSI and no SIC.
% Use x2=0 for the interference-free reference. Each row is one user.
M = numel(x1);
K = numel(x2);
I = zeros(2,numel(snrDB));
se = I;
% With orthogonal PAM, the other axis cancels from each likelihood ratio.
orthogonal = isreal(x1) && all(real(x2)==0);
levels = unique(real(x1));
squareQAM = M>=16 && numel(levels)^2==M && ...
    isequal(sort(x1),sort(reshape(levels(:)+1i*levels(:).',1,[])));
for k = 1:numel(snrDB)
    g = 10^(snrDB(k)/20);
    if fading
        % Circular noise is invariant under removal of the known phase.
        g = g*abs(cn(stream,N));
    end
    z = cn(stream,N);
    i = randi(stream,M,N,1);
    j = randi(stream,K,N,1);
    samples = zeros(N,2);
    for first=1:2048:N
        b = first:min(first+2047,N);
        h = g;
        if fading, h = g(b); end
        n = z(b);
        dx = h.*(x1(i(b)).'-x1);
        L1 = sum(exp(-abs(n+dx).^2),2);
        L0 = exp(-abs(n).^2);
        if K==1
            samples(b,1) = log2(M*L0./L1);
            continue
        end
        dy = h.*(x2(j(b)).'-x2);
        L2 = sum(exp(-abs(n+dy).^2),2);
        if orthogonal
            samples(b,:) = log2([M*L0./L1 K*L0./L2]);
            continue
        end
        % Sum the joint likelihood over every candidate pair. For square
        % QAM, factor the inner sum into its two real PAM components.
        if squareQAM
            u = n + dy + h.*x1(i(b)).';
            sr = zeros(size(u)); si = sr;
            for a = reshape(levels,1,[])
                sr = sr + exp(-(real(u)-h*a).^2);
                si = si + exp(-(imag(u)-h*a).^2);
            end
            L = sum(sr.*si,2);
        else
            L = zeros(numel(b),1);
            for t=1:K
                L = L + sum(exp(-abs(n+dy(:,t)+dx).^2),2);
            end
        end
        % L2 fixes the transmitted index of user 1, and conversely.
        samples(b,:) = log2([M*L2./L K*L1./L]);
    end
    I(:,k) = mean(samples,1).';
    se(:,k) = std(samples,0,1).'/sqrt(N);
end
end

function z = cn(stream,N)
z = (randn(stream,N,1)+1i*randn(stream,N,1))/sqrt(2);
end
