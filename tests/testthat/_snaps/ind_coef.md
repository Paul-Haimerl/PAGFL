# the S3 methods render the individual block as a pointer

    Call:
    grouped_plm(formula = y ~ x + z - 1, data = s$df, groups = s$grp, 
        index = c("i", "t"), ind_coef = "z", verbose = FALSE)
    
    Balanced panel: N = 8, T = 25, obs = 200
    
    Information criterion: 0.34489 
    
    Residuals:
         Min       1Q   Median       3Q      Max 
    -0.65633 -0.19850 -0.01858  0.19619  0.69406 
    
    2 groups:
    1 2 3 4 5 6 7 8 
    1 2 1 2 1 2 1 2 
    
    Coefficients:
                    x
    Group 1  0.96469
    Group 2 -1.47232
    
    Individual coefficients: 8 x 1 
    (see $coefficients_ind)
    
    Residual standard error: 0.30052 on 183 degrees of freedom
    Mean squared error: 0.08263
    Multiple R-squared: 0.93914, Adjusted R-squared: 0.93382 

