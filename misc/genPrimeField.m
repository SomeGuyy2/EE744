function [gf,opTable] = genPrimeField(order)
    % Function to generate a prime Galois (Finite) Field of given order

    % Check that order is prime
    if ~isprime(order)
       error('This function only supports prime number order') ;
    end

    % Create Galois Field
    gf = unique([0 1 (1:order)-1]); %Must have zero and unit elements (0 & 1)

    % Create mult and addition table
    dim1 = gf;
    dim2 = gf.';

    opTable.mult     = NaN(order);
    opTable.addition = NaN(order);

    for ii = 1:numel(dim1)
        for jj = 1:numel(dim2)
           opTable.mult(ii,jj)     = mod(dim1(ii)*dim2(jj),order);
           opTable.addition(ii,jj) = mod(dim1(ii)+dim2(jj),order);
        end
    end

    % Check that no elements not in field were generated (Closded under
    % mult & add)
    if ~all(ismember(unique(opTable.mult),gf.')) || ~all(ismember(unique(opTable.addition),gf.'))
        error('Finite field generation failed');
    end
end