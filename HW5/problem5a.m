clear;
close all
dbstop if error
% clc

% Will Guy
% EE 744
% HW5
% Problem 5a

% Probability Domain SPA

MAX_NUM_ITER = 1e4;

% Inputs
yVec = [0.2 0.2 -0.9 0.6 0.5 -1.1 -0.4 -1.2];
sigma = sqrt(0.5);

% Set parity matrix H
H = [1 1 1 0 0 0 0 0;
     0 0 0 1 1 1 0 0;
     1 0 0 1 0 0 1 0;
     0 1 0 0 1 0 0 1;
     ];

% Initialize
y = repmat(yVec,size(H,1),1) .* H;
y(y == 0) = NaN;

p_j_0 = calc_pr_cj_b_yj(0,yVec,sigma);
p_j_1 = calc_pr_cj_b_yj(1,yVec,sigma);

p_ji_0 = calc_pr_cj_b_yj(0,y,sigma);
p_ji_1 = calc_pr_cj_b_yj(1,y,sigma);

p_ij_0 = NaN(size(H));
p_ij_1 = NaN(size(H));

v = NaN(1,size(y,2));

P_j_0 = NaN(1,numel(yVec));
P_j_1 = NaN(1,numel(yVec));



% Iterate
for iter = 1:MAX_NUM_ITER

    % Update CN processors
    for cn = 1:size(H,1)
        
        % Loop over each VN connected to CN(cn)
        for vn = 1:size(H,2)

            % Check Hij is 1
            if ~H(cn,vn)
                continue;
            end

            % Calculate p_ij(b) at each CN for every VN
            p_ij_0(cn,vn) = calc_p_ij(0, p_ji_1(cn,:), vn);
            p_ij_1(cn,vn) = calc_p_ij(1, p_ji_1(cn,:), vn);

            assert(p_ij_0(cn,vn) + p_ij_1(cn,vn), 1);
            
        end
    end


    % Update VN processors
    for vn = 1:size(H,2)

        % Loop over each CN connected to VN(vn)
        for cn = 1:size(H,1)

            % Check Hij is 1
            if ~H(cn,vn)
                continue;
            end

            % Calculate p_ji(b) at each VN for every CN
            p_ji_0(cn,vn) = calc_p_ji(0, p_j_0(vn), p_ij_0(:,vn), cn);
            p_ji_1(cn,vn) = calc_p_ji(1, p_j_1(vn), p_ij_1(:,vn), cn);

            % Select Kij to ensure p_ji(0) + p_ji(1) = 1
            K = 1/(p_ji_0(cn,vn) + p_ji_1(cn,vn));
            p_ji_0(cn,vn) = K * p_ji_0(cn,vn);
            p_ji_1(cn,vn) = K * p_ji_1(cn,vn);

            assert(p_ji_0(cn,vn) + p_ji_1(cn,vn), 1);

        end

    end


    % Compute P_j(b)
    for vn = 1:size(H,2)
        
        % Grab the p_ij's for this VN and compute P_j(b)
        these_p_ij_0 = p_ij_0(:,vn);
        these_p_ij_1 = p_ij_1(:,vn);

        % Grab the channel value for this VN 
        P_j_0(vn) = calc_P_j(p_j_0(vn), these_p_ij_0);
        P_j_1(vn) = calc_P_j(p_j_1(vn), these_p_ij_1);

        % Select Kij to ensure P_j(0) + P_j(1) = 1
        K = 1/(P_j_0(vn) + P_j_1(vn));
        P_j_0(vn) = K * P_j_0(vn);
        P_j_1(vn) = K * P_j_1(vn);

        assert(P_j_0(vn) + P_j_1(vn), 1);


        % Make hard decision on codeword v
        if P_j_1(vn) > P_j_0(vn)
            v(vn) = 1;
        else
            v(vn) = 0;
        end

    end

    % Check if we have a codeword
    if ~sum(mod( v*H.' , 2 ))
        break
    end

end

% Print output
fprintf('Probability Domain SPA Decoding\n');
fprintf('==================================\n');
fprintf('y: [%s]\n', num2str(yVec));
fprintf('v: [%s]\n', num2str(v));
fprintf('Decoded v in %d iterations\n\n', iter);
fprintf('Final Cumulative Prob. for each VN: \n[%s]\n',num2str(P_j_1));





%% Processor Functions

% Pr(c_j = b | y_j) (Bi-AWGN Channel information)
function pr = calc_pr_cj_b_yj(b, yj, sigma)

    if ~(b == 0 || b == 1)
        error('b must be 0 or 1');
    end

    b = (-1)^b;
    
    if numel(yj) > 1
        b = b .* ones(size(yj));
    end
    
    pr = (1./(sqrt(2.*pi) .* sigma)) .* exp( -1.* ((yj - b).^2) ./ (2.*(sigma.^2)));
    % pr = normpdf(yj,b,sigma);
end


% p_ij(b) (CN processor)
function p_ij = calc_p_ij(b, p_ji_1, j)

    if ~(b == 0 || b == 1)
        error('b must be 0 or 1');
    end

    prod = 1;
    for ii = 1:numel(p_ji_1)
        if ii == j || isnan(p_ji_1(ii)) % Skip this VN and any not connected to this CN
            continue;
        end

        prod = prod .* (1 - (2 * p_ji_1(ii)));
    end

    b = (-1)^b;
    p_ij = 0.5 + (0.5.*b.*prod);

end


% p_ji(b) (VN processor)
function p_ji = calc_p_ji(b, p_j, p_ij, i)

    if ~(b == 0 || b == 1)
        error('b must be 0 or 1');
    end

    prod = 1;
    for ii = 1:numel(p_ij)
        if ii == i || isnan(p_ij(ii)) % Skip this CN and any not connected to this VN
            continue;
        end

        prod = prod .* p_ij(ii);
    end

    p_ji = p_j .* prod;
end


% P_j(b)
function P_j = calc_P_j(p_j, p_ij)
    
    prod = 1;
    for ii = 1:numel(p_ij)
        if ~isnan(p_ij(ii)) % Only grab neighbors
            prod = prod .* p_ij(ii);
        end
    end
    
    P_j = p_j .* prod;

end