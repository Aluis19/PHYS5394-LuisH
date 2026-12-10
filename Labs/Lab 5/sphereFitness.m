function fitVal = sphereFitness(xVec, params)
% Evaluate the Sphere objective for each row of standardized coordinates.

validPts = crcbchkstdsrchrng(xVec);
fitVal = inf(size(xVec, 1), 1);

x = s2rv(xVec(validPts, :), params);
fitVal(validPts) = sum(x.^2, 2);
end