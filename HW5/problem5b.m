clear;
close all
dbstop if error
% clc

% Will Guy
% EE 744
% HW5
% Problem 5b

% Log Domain SPA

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

L_ji = calc_L_j(y,sigma);
L_ij = NaN(size(H));

v = NaN(1,size(y,2));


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

            % Calculate L_ij at each CN for every VN
            L_ij(cn,vn) = calc_L_ij(L_ji(cn,:), vn);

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

            % Calculate L_ji at each VN for every CN
            L_ji(cn,vn) = calc_L_ji(y(cn,vn), L_ij(:,vn), cn, sigma);

        end

    end


    % Compute P_j(b)
    L_j_total = NaN(1,numel(yVec));

    for vn = 1:size(H,2)
        
        % Grab the p_ij's for this VN and compute P_j(b)
        these_L_ij = L_ij(:,vn);

        % Grab the channel value for this VN
        L_j = calc_L_j(yVec(vn), sigma);

        % Calculate the L_j_total
        L_j_total(vn) = sum([L_j these_L_ij.'],'omitnan');

        % Make hard decision on codeword v
        if L_j_total(vn) < 0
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
fprintf('Log Domain SPA Decoding\n');
fprintf('==================================\n');
fprintf('y: [%s]\n', num2str(yVec));
fprintf('v: [%s]\n', num2str(v));
fprintf('Decoded v in %d iterations\n\n', iter);
fprintf('Final Cumulative LLRs. for each VN: \n[%s]\n',num2str(L_j_total));





%% Processor Functions

% L_j(cj | yj) (Bi-AWGN Channel information)
function L_j = calc_L_j(yj,sigma)

    L_j = (2.*yj) ./ (sigma^2);

    % pr0 = (1./(sqrt(2.*pi) .* sigma)) .* exp( -1.* ((yj - 1).^2) ./ (2.*(sigma.^2)));
    % pr1 = (1./(sqrt(2.*pi) .* sigma)) .* exp( -1.* ((yj + 1).^2) ./ (2.*(sigma.^2)));
    % 
    % L_j = log(pr0 ./ pr1);
end

% L_ij (CN Processor)
function L_ij = calc_L_ij(L_ji, j)

    prod = 1;
    for ii = 1:numel(L_ji)
        if ii == j || isnan(L_ji(ii)) % Skip this VN and any not connected to this CN
            continue;
        end

        prod = prod .* tanh(0.5 .* L_ji(ii));
    end

    L_ij = 2 .* atanh(prod);

end

% L_ji (VN Processor)
function L_ji = calc_L_ji(yj, L_ij, i, sigma)
    summation = 0;
    for ii = 1:numel(L_ij)
        if ii == i || isnan(L_ij(ii)) % Skip this CN and any not connected to this VN
            continue;
        end

        summation = summation + L_ij(ii);
    end

    L_ji = calc_L_j(yj, sigma) + summation;
    
end