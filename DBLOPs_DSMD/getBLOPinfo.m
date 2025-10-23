function BI = getBLOPinfo(testFuncName,dim)

[benchmark,fno] = splitFuncName(testFuncName);

if nargin > 1
    fno = fno(:);
    if length(fno)>1
        BI = [];
        for i = fno'
            if nargin == 3
                BI = [BI;getBLOPinfo(benchmark,i,dim)];
            else
                BI = [BI;getBLOPinfo(benchmark,i)];
            end
        end
        return;
    end
end

if strcmp(benchmark,'DSMD')
    if nargin == 3
        if dim == 5
            ulDim = 2;
            llDim = 3;
        elseif dim == 10 || dim == 20
            ulDim = dim / 2;
            llDim = dim / 2;
        else
            error('no supported dimensionality');
        end
    else
        ulDim=2; llDim=3;
    end

    %% decision variable decomposition
    switch fno
        case 6
            r = floor(ulDim/2);
            p = ulDim - r;
            q = floor((llDim - r)/2 - eps);
            s = ceil((llDim - r)/2 + eps);
        case {1,2,3,4,5,7,8,9,10,11,12,21,22}
            r = floor(ulDim/2);
            p = ulDim - r;
            q = llDim - r;
    end
    %% boundaries
    switch fno
        case 1 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = [-5*ones(1,q) -pi/2*ones(1,r)+eps];
            llDimMax = [10*ones(1,q)  pi/2*ones(1,r)-eps];
        case 2 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) eps*ones(1,r)];
            llDimMax = [10*ones(1,q) exp(1)*ones(1,r)];
        case 3 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = [-5*ones(1,q) -pi/2*ones(1,r)+eps];
            llDimMax = [10*ones(1,q)  pi/2*ones(1,r)-eps];
        case 4 %ok
            ulDimMin = [-5*ones(1,p) -1*ones(1,r)];
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) zeros(1,r)];
            llDimMax = [10*ones(1,q) exp(1)*ones(1,r)];
        case 5 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = [-5*ones(1,q) -5*ones(1,r)];
            llDimMax = [10*ones(1,q) 10*ones(1,r)];
        case 6 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = -5*ones(1,llDim);
            llDimMax = 10*ones(1,llDim);
        case 7 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) eps*ones(1,r)];
            llDimMax = [10*ones(1,q) exp(1)*ones(1,r)];
        case 8 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = [-5*ones(1,q) -5*ones(1,r)];
            llDimMax = [10*ones(1,q) 10*ones(1,r)];
        case 9 %ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) -1+eps*ones(1,r)];
            llDimMax = [10*ones(1,q) -1+exp(1)*ones(1,r)];
        case 10	%ok
            ulDimMin = -5*ones(1,ulDim);
            ulDimMax = 10*ones(1,ulDim);
            llDimMin = [-5*ones(1,q) -pi/2*ones(1,r)+eps];
            llDimMax = [10*ones(1,q)  pi/2*ones(1,r)-eps];
        case 11 %ok
            ulDimMin = [-5*ones(1,p) -1*ones(1,r)];
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) 1/exp(1)*ones(1,r)];
            llDimMax = [10*ones(1,q) exp(1)*ones(1,r)];
        case 12 %???? inconsistent with the paper
            ulDimMin = [-5*ones(1,p) -1*ones(1,r)];
            ulDimMax = [10*ones(1,p) 1*ones(1,r)];
            llDimMin = [-5*ones(1,q) -pi/4*ones(1,r)+eps];
            llDimMax = [10*ones(1,q)  pi/4*ones(1,r)-eps];
    end
    %% number of constraints
    ul_ieqcon_num = 0;
    ll_ieqcon_num = 0;
    ul_eqcon_num = 0;
    ll_eqcon_num = 0;
end

BI.u_ieqcon_num = ul_ieqcon_num;
BI.l_ieqcon_num = ll_ieqcon_num;
BI.u_eqcon_num = ul_eqcon_num;
BI.l_eqcon_num = ll_eqcon_num;

BI.u_dim = ulDim;
BI.l_dim = llDim;
BI.dim = ulDim + llDim;

BI.u_lb = ulDimMin;
BI.u_ub = ulDimMax;
BI.l_lb = llDimMin;
BI.l_ub = llDimMax;
BI.xrange = [ulDimMin llDimMin;ulDimMax llDimMax];

BI.fn = testFuncName;

function [benchmark, fno] = splitFuncName(funcName)
idx = regexp(funcName, '\d', 'once');
benchmark = extractBefore(funcName, idx);
fno = str2double(extractAfter(funcName, idx - 1));
