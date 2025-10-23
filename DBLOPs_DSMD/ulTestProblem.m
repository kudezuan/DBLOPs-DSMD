function [functionValue,equalityConstrVals,inequalityConstrVals]=ulTestProblem(ulPop, llPop, BI)

    %This function evaluates the upper level objective values and constraints
    %for a set of upper level members and their corresponding lower level members.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    fhandle = str2func(BI.fn);
    noOfMembers = size(ulPop,1);

    equalityConstrVals = [];
    inequalityConstrVals = [];

    Tmax = BI.T_parameter(1,4)/BI.T_parameter(1,2);
    BI.maxt= 1/BI.T_parameter(1,1)*(Tmax-1);
    
    for i=1:noOfMembers
        [functionValue(i,:),equalityConstrValsTemp,inequalityConstrValsTemp] = fhandle(ulPop(i,:), llPop(i,:),BI);
        
        if ~isempty(equalityConstrValsTemp)
            equalityConstrVals(i,:) = equalityConstrValsTemp;
        end
        if ~isempty(inequalityConstrValsTemp)
            inequalityConstrVals(i,:) = inequalityConstrValsTemp;
        end
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    
function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD1(xu,xl,BI)
    
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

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

    
    functionValue = sum((xu1 - G1).^2) ...
                    + sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) + sum((xu2 - G4 - tan(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    

function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD2(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = BI.alpha / BI.maxt * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * (BI.l_ub(1,1) + BI.l_lb(1,1)) - 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1)) ;

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
            % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(pi/4 * BI.t + 0.5*pi) + params.B;
            G2 = params.C * sin(20*pi /3 * BI.t) + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * BI.t + params.F;
            G4 = 0;
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    - sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - G4 - log(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD3(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

        % 根据changmode设置时变参数
    switch changmode
            % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * cos(20/3*pi * BI.t) + params.B;
            G2 = params.C * sin(pi/4 * BI.t + 1.5*pi) + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(20/3*pi * BI.t) + params.F;
            G4 = 0;
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    + sum((xl1 -G3).^2) ...
                    + sum((xu2 - G2).^2) + sum((xu2.^2 -G4 - tan(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD4(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end     

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
            % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(20/3*pi*BI.t) + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + pi) + params.F;
            G4 = 0;
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end    

    functionValue = sum((xu1 - G1).^2) ...
                - sum((xl1 -G3).^2) ...
                + sum((xu2 - G2).^2) - sum((abs(xu2) - G4 - log(1+xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD5(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1) -2);

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);
    
    % 根据changmode设置时变参数
    switch changmode
            % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(4*pi*BI.t + 0.5*pi) + params.B;
            G2 = params.C * cos(4*pi * BI.t + pi) + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + 0.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    term2 = 0;
    for i=1:q-1
        term2 = term2 + (xl1(i+1) - G3 - (xl1(i) - G3).^2).^2 + (xl1(i) -G3 - 1).^2;
    end
    
    %Same as smd5
    functionValue = sum((xu1 - G1).^2) ...
                - term2 ...
                + sum((xu2 - G2).^2) - sum((abs(xu2) - G4 - xl2.^2).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD6(xu,xl,BI)
    
    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = floor((length(xl) - r)/2 - eps);
    s = ceil((length(xl) - r)/2 + eps);

    params.A = BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) - 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1)) ;
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q+s);
    xl2 = xl(q+s+1:q+s+r);

    % 根据changmode设置时变参数
    switch changmode
            % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * sin(pi/4*BI.t + 1.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    - sum((xl1(1:q) - G3).^2) + sum((xl1(q+1:q+s)).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - xl2).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD7(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(20/3*pi*BI.t) + params.B;
            G2 = params.C * cos(20/3*pi * BI.t) + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end
    
        % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3恒为0，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(pi/2*BI.t) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    m = [1:p];
    functionValue = 1+1/400*sum((xu1 - G1).^2) - prod(cos((xu1 - G1)./sqrt(m))) ...
                    - sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - log(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD8(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * BI.alpha * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1));
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1) - 2);

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(4*pi * BI.t + 0.5*pi) + params.B;
            G2 = params.C * sin(4*pi * BI.t + 0.5*pi) + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(4*pi * BI.t+pi) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    term2 = 0;
    for i=1:q-1
        term2 = term2 + (xl1(i+1) - G3 - (xl1(i) - G3).^2).^2 + (xl1(i) -G3 - 1).^2;
    end
    
    functionValue = 20+exp(1)-20*exp(-0.2*sqrt(1/p*sum((xu1- G1).^2))) - exp(1/p*sum(cos(2*pi*(xu1 - G1))))  ...
                - term2 ...
                + sum((xu2 - G2).^2) - sum((xu2 - xl2.^3).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD9(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = -1*BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) + 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.C = -1*BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) + 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.E = -1*BI.alpha / BI.maxt * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * (BI.l_ub(1,1) + BI.l_lb(1,1)) + 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1)) ;

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

        % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

        % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * BI.t + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    - sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - log(1+xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD10(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end
    
    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

        % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * cos(20/3*pi * BI.t) + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(pi/4 * BI.t + pi) + params.F;
            G4 = 0;
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    + sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - tan(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD11(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * BI.alpha * (BI.u_ub(1,1) + BI.u_lb(1,1));
    params.C = BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) - 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * sin(pi/4 * BI.t + 0.5*pi) + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * sin(pi/4*BI.t + 0.5*pi) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    functionValue = sum((xu1 - G1).^2) ...
                    - sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - log(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [functionValue,equalityConstrVals,inequalityConstrVals] = DSMD12(xu,xl,BI)

    if isfield(BI, 'changmode')
        changmode = BI.changmode;
    else
        changmode = 1; % 默认全变
    end

    r = floor(length(xu)/2);
    p = length(xu) - r;
    q = length(xl) - r;

    params.A = -1*BI.alpha / BI.maxt * (BI.u_ub(1,1) - BI.u_lb(1,1));
    params.B = 0.5 * (BI.u_ub(1,1) + BI.u_lb(1,1)) + 0.5 * BI.alpha * (BI.u_ub(1,1) - BI.u_lb(1,1)) ;
    params.C = -1*BI.alpha / BI.maxt * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1));
    params.D = 0.5 * (BI.u_ub(1,p+1) + BI.u_lb(1,p+1)) + 0.5 * BI.alpha * (BI.u_ub(1,p+1) - BI.u_lb(1,p+1)) ;
    params.E = 0.5 * BI.alpha * (BI.l_ub(1,1) - BI.l_lb(1,1));
    params.F = 0.5 * BI.alpha * (BI.l_ub(1,1) + BI.l_lb(1,1));

    xu1 = xu(1:p);
    xu2 = xu(p+1:p+r);

    xl1 = xl(1:q);
    xl2 = xl(q+1:q+r);

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 2: G1和G2均变化 (全变 或 只变上层)
        case {1, 2}
            G1 = params.A * BI.t + params.B;
            G2 = params.C * BI.t + params.D;
            % Case 0 和 3: G1和G2均为0 (全不变 或 只变下层)
        case {0, 3}
            G1 = 0;
            G2 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end

    % 根据changmode设置时变参数
    switch changmode
        % Case 1 和 3: G3变化，G4恒为0 (全变 或 只变下层)
        case {1, 3}
            G3 = params.E * cos(pi/2*BI.t) + params.F;
            G4 = 0;  % G4恒为0
        % Case 0 和 2: G3和G4均为0 (全不变 或 只变上层)
        case {0, 2}
            G3 = 0;
            G4 = 0;
        otherwise
            error('changmode should be 0, 1, 2, or 3');
    end


    % functionValue = sum((xu1 - G1).^2) ...
    %                 + sum((xl1 - G3).^2) ...
    %                 + sum((xu2 - G2).^2) + sum(tan(abs(xl2))) - sum((xu2 - tan(xl2)).^2);
    functionValue = sum((xu1 - G1).^2) ...
                    + sum((xl1 - G3).^2) ...
                    + sum((xu2 - G2).^2) - sum((xu2 - tan(xl2)).^2);

    functionValue = functionValue;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Write the constraints here
    inequalityConstrVals = [];
    equalityConstrVals = [];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%