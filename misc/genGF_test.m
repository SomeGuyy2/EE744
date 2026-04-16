function [gf,alphaExp] = genGF(order,varargin)
%GEN Summary of this function goes here

    if nargin > 1
        % Generate extended field
        if ~nargin == 2
            error('Must provide primitive polynomial coefficients and prime field value they are primitive over');
        end
    
        %TODO: Check varargin(2) is a factor of "order"
    
    else
    
        % Generate prime field
        gf = genPrimeField(order);
        alphaExp = [-inf 1:order-1]; %CHECK
        return
    end
    
    % Set coefficients of primitive polynomial
    p = varargin{1};
    
    % Set value of prime field value that primitive polynomial is primitive
    % over
    primeFieldVal = varargin{2};
    numDigits = log(order)/log(primeFieldVal); %i.e., order 16 defined for GF(2) = 4, since 2^4 = 16

    if abs(numDigits-round(numDigits)) < 1e-6
        numDigits = round(numDigits);
    end

    
    % Initialize GF
    gf       = NaN(order,numDigits);
    alphaExp = NaN(order,1);

    % Set zero element % alpha exponent (alpha = root of primitive
    % polynomial)
    gf(1,:)       = zeros(1,numDigits);
    alphaExp(1) = -inf;

    % Set alpha^0
    gf(2,:) = [1 gf(1,2:end)];
    alphaExp(2) = 0;
    
    % Use a "shift register" approach to generate the rest of the extended
    % field

    for ii = 3:size(gf,1)+1
    
        alphaExp(ii) = ii-2;

        % Set this iteration's first two elements
        minP0 = mod(-1*p(1),primeFieldVal);
        minP1 = mod(-1*p(2),primeFieldVal);
        minP2 = mod(-1*p(3),primeFieldVal);

        temp0 = mod(gf(ii-1,end)*minP0,primeFieldVal);
        temp1 = mod(gf(ii-1,1) + minP1*gf(ii-1,end),primeFieldVal);
        temp2 = mod(gf(ii-1,2) + minP2*gf(ii-1,end),primeFieldVal);

        % Assign this iteration of GF
        if ii ~= size(gf,1)+1
            % Shift elements right
            gf(ii,:) = circshift(gf(ii-1,:),1); %Correct amount of shift?
            gf(ii,1) = temp0;
            gf(ii,2) = temp1; 
            gf(ii,3) = temp2;
        else
            % Check that we have wrapped around
            tempGF = circshift(gf(ii-1,:),1);
            tempGF(1) = temp0;
            tempGF(2) = temp1;
            tempGF(3) = temp2;
            assert(isequal(tempGF,gf(2,:)))
            % return;
        end
    end

    % Check that values in the extended field are made up of only values in
    % the prime field
    primeField = genPrimeField(primeFieldVal);
    assert(isequal(unique(gf).',primeField));


    
    % TODO: Check that the prime field is present in the extended field
    % primeField = genPrimeField(primeFieldVal);
    % assert(ismember(primeField,gf));
    % assert(isequal(primeField,unique())

end