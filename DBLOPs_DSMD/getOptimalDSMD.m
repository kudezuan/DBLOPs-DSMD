function [Variable_opt, FunctionValue_opt]=getOptimalDSMD(testProblemName,BI)

    Variable_opt = [];
    FunctionValue_opt = [];
    BI.fn = testProblemName;
    ulTestProblem = str2func(BI.ulTestProblem);
    llTestProblem = str2func(BI.llTestProblem);
    
    Tmax = BI.T_parameter(1,4)/BI.T_parameter(1,2);
    BI.maxt= 1/BI.T_parameter(1,1)*(Tmax-1);

    for T = 1:(BI.T_parameter(1,4)/BI.T_parameter(1,2))
        BI.t= 1/BI.T_parameter(1,1)*(T-1);
        fhandle = str2func([testProblemName, '_u']);
        [xu_opt,G1,G2] = fhandle(BI);
        fhandle = str2func([testProblemName, '_l']);
        [xl_opt] = fhandle(BI,G1,G2);
        x_opt = [xu_opt,xl_opt]';
        Variable_opt = [Variable_opt,x_opt];
        yu_opt = ulTestProblem(xu_opt, xl_opt, BI);
        yl_opt = llTestProblem(xu_opt, xl_opt, BI);
        y_opt = [yu_opt,yl_opt]';
        FunctionValue_opt = [FunctionValue_opt,y_opt];
    end
end

%% DSMD1 最优解函数
function [xu_opt,G1,G2] = DSMD1_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(pi/4 * BI.t + 0.5*pi) + params.B;
            G2 = params.C * cos(4*pi * BI.t + pi) + params.D;
        % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD1_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
        
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));
    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * sin(pi/4 * BI.t + 0.5*pi) + params.F;
            G4 = 0;
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = atan(G2 - G4);
end

%% DSMD2 最优解函数
function [xu_opt,G1,G2] = DSMD2_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
        
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    % 根据changmode设置时变参数
    switch changmode
        case {1, 2}
            G1 = params.A * sin(pi/4 * BI.t + 0.5*pi) + params.B;
            G2 = params.C * sin(20*pi /3 * BI.t) + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD2_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
        
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = BI.alpha / BI.maxt * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * (BI.l_ub(1,1) + BI.l_lb(1,1)) - 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1)) ;
    switch changmode
        case {1, 3}
            G3 = params.E * BI.t + params.F;
            G4 = 0;
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = exp(G2 - G4);
end

%% DSMD3 最优解函数
function [xu_opt,G1,G2] = DSMD3_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    switch changmode
        case {1, 2}
            G1 = params.A * cos(20/3*pi * BI.t) + params.B;
            G2 = params.C * sin(pi/4 * BI.t + 1.5*pi) + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD3_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));
    switch changmode
        case {1, 3}
            G3 = params.E * cos(20/3*pi * BI.t) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = atan((G2)^2 - G4);
end

%% DSMD4 最优解函数
function [xu_opt,G1,G2] = DSMD4_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * sin(20/3*pi*BI.t) + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD4_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));
    switch changmode
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + pi) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = exp(abs(G2) - G4) - 1;
end

%% DSMD5 最优解函数
function [xu_opt,G1,G2] = DSMD5_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));


    switch changmode
        case {1, 2}
            G1 = params.A * sin(4*pi*BI.t + 0.5*pi) + params.B;
            G2 = params.C * cos(4*pi * BI.t + pi) + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD5_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1)-2);

    switch changmode
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + 0.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    % Rosenbrock链的最优解：xl1 = G3 + 1
    xl_opt(1:q) = G3 + 1;
    xl_opt(q+1:q+r) = sqrt(abs(G2) - G4);
end

%% DSMD6 最优解函数
function [xu_opt,G1,G2] = DSMD6_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;

    params.A = BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) - 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1)) ;
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD6_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = floor((BI.l_dim - r)/2 - eps);
    s = ceil((BI.l_dim - r)/2 + eps);
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    switch changmode
        case {1, 3}
            G3 = params.E * sin(pi/4*BI.t + 1.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+s) = 0; % 使相邻项相等最小化差值
    xl_opt(q+s+1:q+s+r) = G2 - G4;
end

%% DSMD7 最优解函数
function [xu_opt,G1,G2] = DSMD7_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    switch changmode
        case {1, 2}
            G1 = params.A * sin(20/3*pi*BI.t) + params.B;
            G2 = params.C * cos(20/3*pi * BI.t) + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    % Griewank函数的最优解
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD7_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;

    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    switch changmode
        case {1, 3}
            G3 = params.E * cos(pi/2*BI.t) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = exp(G2 - G4);
end

%% DSMD8 最优解函数
function [xu_opt,G1,G2] = DSMD8_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    switch changmode
        case {1, 2}
            G1 = params.A * sin(4*pi * BI.t + 0.5*pi) + params.B;
            G2 = params.C * sin(4*pi * BI.t + 0.5*pi) + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    % Ackley函数的最优解
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD8_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1) - 2);
    switch changmode
        case {1, 3}
            G3 = params.E * cos(4*pi * BI.t+pi) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    % Rosenbrock链的最优解
    xl_opt(1:q) = G3 + 1;
    xl_opt(q+1:q+r) = nthroot((G2 - G4),3);
end

%% DSMD9 最优解函数
function [xu_opt,G1,G2] = DSMD9_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = -1*BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) + 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1)) ;
    params.C = -1*BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) + 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD9_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = -1*BI.alpha / BI.maxt * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * (BI.l_ub(1,1) + BI.l_lb(1,1)) + 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1)) ;

    switch changmode
        case {1, 3}
            G3 = params.E * BI.t + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = exp(G2 - G4) - 1;
end

%% DSMD10 最优解函数
function [xu_opt,G1,G2] = DSMD10_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * cos(20/3*pi * BI.t) + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD10_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    switch changmode
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + pi) + params.F;
            G4 = 0;
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = atan(G2 - G4);
end

%% DSMD11 最优解函数
function [xu_opt,G1,G2] = DSMD11_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * sin(pi/4 * BI.t + 0.5*pi) + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD11_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    switch changmode
        case {1, 3}
            G3 = params.E * sin(pi/4*BI.t + 0.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = exp(G2 - G4);
end

%% DSMD12 最优解函数
function [xu_opt,G1,G2] = DSMD12_u(BI)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
     
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.A = -1*BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) + 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1)) ;
    params.C = -1*BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) + 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    switch changmode
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xu_opt(1:p) = G1;
    xu_opt(p+1:p+r) = G2;
end

function [xl_opt] = DSMD12_l(BI,G1,G2)
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    
    
    r = floor(BI.u_dim/2);
    p = BI.u_dim - r;
    q = BI.l_dim - r;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    switch changmode
        case {1, 3}
            G3 = params.E * cos(pi/2*BI.t) + params.F;
            G4 = 0;  % G4恒为0
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    xl_opt(1:q) = G3;
    xl_opt(q+1:q+r) = atan(G2 - G4);
end