Midterm
================
Ruihan Ding
28-03-26

Import and clean the data.

``` r
load("datA.RData") 
datA <- datA[ , -1]

for (col in c("menopause", "race", "tumor_grade", "ER", "PR", "HER2",
              "stage", "surgery", "chemo", "hormonal_therapy")) {
  datA[[col]] <- factor(datA[[col]])
}
```

Split the data into training and testing datasets.

``` r
set.seed(45)
data_split <- initial_split(datA, prop = 0.8)
training_data  <- training(data_split) |> na.omit()
testing_data   <- testing(data_split) |> na.omit()
```

# Q1

## Linear regression

``` r
set.seed(45)

ctrl <- trainControl(method = "cv", number = 10)

lm_fit <- train(log_PFS ~ .,
                data = training_data,
                method = "lm",
                trControl = ctrl)

summary(lm_fit$finalModel) 
```

    ## 
    ## Call:
    ## lm(formula = .outcome ~ ., data = dat)
    ## 
    ## Residuals:
    ##      Min       1Q   Median       3Q      Max 
    ## -2.64114 -0.46498  0.00564  0.45172  2.64412 
    ## 
    ## Coefficients:
    ##                     Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)        2.7083945  0.1558621  17.377  < 2e-16 ***
    ## age               -0.0049675  0.0021600  -2.300 0.021594 *  
    ## menopause1         0.0790396  0.0532476   1.484 0.137908    
    ## race2              0.0226667  0.0508169   0.446 0.655625    
    ## race3              0.0384089  0.0630877   0.609 0.542733    
    ## race4             -0.0856518  0.0528179  -1.622 0.105079    
    ## bmi                0.0004619  0.0038121   0.121 0.903570    
    ## tumor_size        -0.0641800  0.0220735  -2.908 0.003693 ** 
    ## tumor_grade2      -0.0385006  0.0518202  -0.743 0.457614    
    ## tumor_grade3      -0.1574170  0.0662563  -2.376 0.017626 *  
    ## lymph_nodes       -0.0624968  0.0109913  -5.686 1.55e-08 ***
    ## ER1                0.2528265  0.0578852   4.368 1.34e-05 ***
    ## PR1               -0.0594198  0.0432893  -1.373 0.170065    
    ## HER21             -0.1501897  0.0434469  -3.457 0.000561 ***
    ## Ki67              -0.0031880  0.0022273  -1.431 0.152542    
    ## stage2             0.0258068  0.0577398   0.447 0.654972    
    ## stage3             0.1171779  0.1152978   1.016 0.309639    
    ## surgery1          -0.0241769  0.0372784  -0.649 0.516725    
    ## chemo1             0.0339157  0.0362850   0.935 0.350084    
    ## hormonal_therapy1  0.1455732  0.0444725   3.273 0.001086 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 0.6959 on 1580 degrees of freedom
    ## Multiple R-squared:  0.192,  Adjusted R-squared:  0.1823 
    ## F-statistic: 19.76 on 19 and 1580 DF,  p-value: < 2.2e-16

## Lasso

``` r
set.seed(45)

lasso.fit = train(log_PFS ~ .,
                  data = training_data,
                  method = "glmnet",
                  tuneGrid = expand.grid(alpha = 1, 
                                         lambda = exp(seq(1, -8, length = 100))),
                  trControl = ctrl)
```

    ## Warning in nominalTrainWorkflow(x = x, y = y, wts = weights, info = trainInfo,
    ## : There were missing values in resampled performance measures.

``` r
plot(lasso.fit, xTrans = log)
```

![](final_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
lasso.fit$bestTune$lambda
```

    ## [1] 0.01672402

``` r
coef(lasso.fit$finalModel, lasso.fit$bestTune$lambda)
```

    ## 20 x 1 sparse Matrix of class "dgCMatrix"
    ##                   s=0.01672402
    ## (Intercept)        2.515946843
    ## age               -0.001465866
    ## menopause1         .          
    ## race2              .          
    ## race3              .          
    ## race4             -0.048401818
    ## bmi                .          
    ## tumor_size        -0.043400940
    ## tumor_grade2       .          
    ## tumor_grade3      -0.096942115
    ## lymph_nodes       -0.054139626
    ## ER1                0.204704187
    ## PR1                .          
    ## HER21             -0.116384659
    ## Ki67              -0.003540053
    ## stage2             .          
    ## stage3             .          
    ## surgery1           .          
    ## chemo1             .          
    ## hormonal_therapy1  0.125584711

## Elastic net

``` r
set.seed(45)

enet.fit = train(log_PFS ~ .,
                 data = training_data,
                 method = "glmnet",
                 tuneGrid = expand.grid(
                   alpha = seq(0, 1, length = 21), 
                   lambda = exp(seq(12, -5, length = 100))),
                 trControl = ctrl)
```

    ## Warning in nominalTrainWorkflow(x = x, y = y, wts = weights, info = trainInfo,
    ## : There were missing values in resampled performance measures.

``` r
enet.fit$bestTune
```

    ##      alpha     lambda
    ## 1010   0.5 0.03160167

``` r
myCol <- rainbow(25)
myPar <- list(superpose.symbol = list(col = myCol),
              superpose.line   = list(col = myCol))
plot(enet.fit, par.settings = myPar, xTrans = log)
```

![](final_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
coef(enet.fit$finalModel, enet.fit$bestTune$lambda)
```

    ## 20 x 1 sparse Matrix of class "dgCMatrix"
    ##                    s=0.03160167
    ## (Intercept)        2.5231316137
    ## age               -0.0015260165
    ## menopause1         .           
    ## race2              .           
    ## race3              .           
    ## race4             -0.0502874535
    ## bmi                .           
    ## tumor_size        -0.0442044285
    ## tumor_grade2       .           
    ## tumor_grade3      -0.0970812971
    ## lymph_nodes       -0.0529510761
    ## ER1                0.2012531942
    ## PR1                .           
    ## HER21             -0.1166909986
    ## Ki67              -0.0036187831
    ## stage2             .           
    ## stage3             .           
    ## surgery1          -0.0005674163
    ## chemo1             .           
    ## hormonal_therapy1  0.1262641544

## MARS

``` r
set.seed(45)

x_train = model.matrix(log_PFS ~ ., training_data)[, -1]
y_train = training_data$log_PFS
x_test = model.matrix(log_PFS ~ ., testing_data)[, -1]
y_test = testing_data$log_PFS

mars_grid = expand.grid(
  degree = 1:3,
  nprune = 2:15
)

mars.fit = train(
  x = x_train,
  y = y_train,
  method = "earth",
  tuneGrid = mars_grid,
  trControl = ctrl
)

ggplot(mars.fit)
```

![](final_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

``` r
mars.fit$bestTune
```

    ##   nprune degree
    ## 9     10      1

``` r
summary(mars.fit$finalModel)
```

    ## Call: earth(x=matrix[1600,19], y=c(3.256,2.36,3...), keepxy=TRUE, degree=1,
    ##             nprune=10)
    ## 
    ##                   coefficients
    ## (Intercept)         2.19193332
    ## ER1                 0.21988808
    ## HER21              -0.14981532
    ## hormonal_therapy1   0.14595611
    ## h(24-bmi)          -0.04870679
    ## h(bmi-24)          -0.02304345
    ## h(tumor_size-0.4)  -0.04546260
    ## h(4-lymph_nodes)    0.07457191
    ## h(lymph_nodes-4)   -0.04933060
    ## h(Ki67-24.3)       -0.01103207
    ## 
    ## Selected 10 of 25 terms, and 7 of 19 predictors (nprune=10)
    ## Termination condition: Reached nk 39
    ## Importance: lymph_nodes, ER1, bmi, HER21, Ki67, hormonal_therapy1, ...
    ## Number of terms at each degree of interaction: 1 9 (additive model)
    ## GCV 0.4888855    RSS 763.7494    GRSq 0.1751086    RSq 0.1935757

## GAM

``` r
set.seed(45)

gam.fit <- train(
  log_PFS ~ age + menopause + race +
    bmi + tumor_size + tumor_grade + lymph_nodes +
    ER + PR + HER2 + Ki67 + stage +
    surgery + chemo + hormonal_therapy,
  data = training_data,
  method = "gam",
  trControl = ctrl)

summary(gam.fit)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## .outcome ~ menopause1 + race2 + race3 + race4 + tumor_grade2 + 
    ##     tumor_grade3 + ER1 + PR1 + HER21 + stage2 + stage3 + surgery1 + 
    ##     chemo1 + hormonal_therapy1 + s(lymph_nodes) + s(tumor_size) + 
    ##     s(bmi) + s(Ki67) + s(age)
    ## 
    ## Parametric coefficients:
    ##                   Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)        1.99051    0.08562  23.249  < 2e-16 ***
    ## menopause1         0.08248    0.05314   1.552 0.120797    
    ## race2              0.03257    0.05040   0.646 0.518210    
    ## race3              0.05014    0.06259   0.801 0.423254    
    ## race4             -0.08559    0.05241  -1.633 0.102617    
    ## tumor_grade2      -0.02859    0.05141  -0.556 0.578166    
    ## tumor_grade3      -0.14560    0.06574  -2.215 0.026910 *  
    ## ER1                0.24670    0.05743   4.296 1.84e-05 ***
    ## PR1               -0.06198    0.04291  -1.444 0.148846    
    ## HER21             -0.15182    0.04309  -3.523 0.000438 ***
    ## stage2             0.04067    0.05936   0.685 0.493388    
    ## stage3             0.09920    0.11487   0.864 0.387970    
    ## surgery1          -0.01971    0.03699  -0.533 0.594228    
    ## chemo1             0.03260    0.03598   0.906 0.365076    
    ## hormonal_therapy1  0.14478    0.04415   3.279 0.001063 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                  edf Ref.df      F  p-value    
    ## s(lymph_nodes) 1.000  1.000 33.442  < 2e-16 ***
    ## s(tumor_size)  1.504  1.876  3.624   0.0185 *  
    ## s(bmi)         4.311  5.354  5.399 5.09e-05 ***
    ## s(Ki67)        1.000  1.000  2.572   0.1089    
    ## s(age)         1.117  1.226  4.407   0.0259 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.197   Deviance explained = 20.9%
    ## GCV = 0.48271  Scale est. = 0.47549   n = 1600

``` r
plot(gam.fit$finalModel)
```

![](final_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-7-2.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-7-3.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-7-4.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-7-5.png)<!-- -->

## Compare models

Compare models using resampling.

``` r
set.seed(45)
resamp = resamples(list(lm = lm_fit,
                        lasso = lasso.fit,
                        enet = enet.fit,
                        mars = mars.fit,
                        gam = gam.fit))

summary(resamp, metric = "RMSE")
```

    ## 
    ## Call:
    ## summary.resamples(object = resamp, metric = "RMSE")
    ## 
    ## Models: lm, lasso, enet, mars, gam 
    ## Number of resamples: 10 
    ## 
    ## RMSE 
    ##            Min.   1st Qu.    Median      Mean   3rd Qu.      Max. NA's
    ## lm    0.6265678 0.6743630 0.6996189 0.7008560 0.7142215 0.7931462    0
    ## lasso 0.6345246 0.6723223 0.6898505 0.6981568 0.7140712 0.7933469    0
    ## enet  0.6344265 0.6724657 0.6898819 0.6981378 0.7140518 0.7928402    0
    ## mars  0.6393124 0.6814946 0.6958095 0.7015167 0.7140679 0.7970847    0
    ## gam   0.6269936 0.6713968 0.6930542 0.6970667 0.7107108 0.7873867    0

``` r
bwplot(resamp, metric = "RMSE")
```

![](final_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

Calculate the test error for Lasso.

``` r
lasso_pred = predict(lasso.fit, newdata = testing_data)
lasso_rmse_A = RMSE(lasso_pred, y_test)
lasso_rmse_A
```

    ## [1] 0.7236833

## Q2

Predict on datB using lasso:

``` r
load("datB.RData")
datB <- datB[, -1]
for (col in c("menopause", "race", "tumor_grade", "ER", "PR", "HER2",
              "stage", "surgery", "chemo", "hormonal_therapy")) {
  datB[[col]] <- factor(datB[[col]])
}

lasso_pred_B <- predict(lasso.fit, newdata = datB)

lasso_rmse_B <- RMSE(lasso_pred_B, datB$log_PFS)
```

Null model RMSE on datB & comparison:

``` r
null_rmse_A <- sd(datA$log_PFS)  
null_rmse_B <- sd(datB$log_PFS)  

rmse_comparison <- data.frame(
  Dataset = c("datA", "datB"),
  Null_RMSE = round(c(null_rmse_A, null_rmse_B), 4),
  Lasso_RMSE = round(c(lasso_rmse_A, lasso_rmse_B), 4)
)

knitr::kable(rmse_comparison,
             col.names = c("Dataset", "Null RMSE", "Lasso RMSE"),
             caption = "Lasso RMSE vs Null model RMSE")
```

| Dataset | Null RMSE | Lasso RMSE |
|:--------|----------:|-----------:|
| datA    |    0.7832 |     0.7237 |
| datB    |    0.7378 |     0.8409 |

Lasso RMSE vs Null model RMSE

Split the data into training and testing datasets.

``` r
set.seed(45)
data_split <- initial_split(datB, prop = 0.8)
training_data_B <- training(data_split) |> na.omit()
testing_data_B <- testing(data_split) |> na.omit()
```

## Linear regression

``` r
set.seed(45)

ctrl <- trainControl(method = "cv", number = 10)

lm_fit <- train(log_PFS ~ .,
                data = training_data_B,
                method = "lm",
                trControl = ctrl)

summary(lm_fit$finalModel)
```

    ## 
    ## Call:
    ## lm(formula = .outcome ~ ., data = dat)
    ## 
    ## Residuals:
    ##      Min       1Q   Median       3Q      Max 
    ## -2.19279 -0.44791  0.01111  0.43593  2.20228 
    ## 
    ## Coefficients:
    ##                    Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)        3.164724   0.145596  21.736  < 2e-16 ***
    ## age               -0.003228   0.002076  -1.555 0.120230    
    ## menopause1        -0.026249   0.048975  -0.536 0.592059    
    ## race2             -0.037958   0.045516  -0.834 0.404431    
    ## race3             -0.064649   0.054907  -1.177 0.239199    
    ## race4              0.082600   0.047682   1.732 0.083413 .  
    ## bmi               -0.004654   0.003324  -1.400 0.161632    
    ## tumor_size        -0.078193   0.021533  -3.631 0.000291 ***
    ## tumor_grade2       0.051700   0.047470   1.089 0.276273    
    ## tumor_grade3      -0.123756   0.065647  -1.885 0.059589 .  
    ## lymph_nodes       -0.034424   0.011289  -3.049 0.002332 ** 
    ## ER1                0.168871   0.062756   2.691 0.007201 ** 
    ## PR1                0.074959   0.040187   1.865 0.062334 .  
    ## HER21              0.084482   0.040011   2.111 0.034889 *  
    ## Ki67              -0.003732   0.002250  -1.659 0.097373 .  
    ## stage2             0.059925   0.054813   1.093 0.274443    
    ## stage3             0.128187   0.115668   1.108 0.267929    
    ## surgery1          -0.052074   0.035805  -1.454 0.146036    
    ## chemo1             0.002815   0.037713   0.075 0.940514    
    ## hormonal_therapy1  0.204255   0.051432   3.971 7.47e-05 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 0.6618 on 1580 degrees of freedom
    ## Multiple R-squared:  0.1916, Adjusted R-squared:  0.1819 
    ## F-statistic: 19.71 on 19 and 1580 DF,  p-value: < 2.2e-16

## Lasso

``` r
set.seed(45)

lasso.fit = train(log_PFS ~ .,
                  data = training_data_B,
                  method = "glmnet",
                  tuneGrid = expand.grid(alpha = 1, 
                                         lambda = exp(seq(1, -8, length = 100))),
                  trControl = ctrl)
```

    ## Warning in nominalTrainWorkflow(x = x, y = y, wts = weights, info = trainInfo,
    ## : There were missing values in resampled performance measures.

``` r
plot(lasso.fit, xTrans = log)
```

![](final_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

``` r
lasso.fit$bestTune$lambda
```

    ## [1] 0.007379194

``` r
coef(lasso.fit$finalModel, lasso.fit$bestTune$lambda)
```

    ## 20 x 1 sparse Matrix of class "dgCMatrix"
    ##                   s=0.007379194
    ## (Intercept)        3.0907791163
    ## age               -0.0028444211
    ## menopause1        -0.0191782272
    ## race2             -0.0172189518
    ## race3             -0.0410693865
    ## race4              0.0702923217
    ## bmi               -0.0035587202
    ## tumor_size        -0.0595726722
    ## tumor_grade2       0.0393468566
    ## tumor_grade3      -0.1260561959
    ## lymph_nodes       -0.0260332092
    ## ER1                0.1671303556
    ## PR1                0.0679533737
    ## HER21              0.0640727630
    ## Ki67              -0.0032748752
    ## stage2             0.0000847264
    ## stage3             .           
    ## surgery1          -0.0386852850
    ## chemo1             .           
    ## hormonal_therapy1  0.1939028517

## Elastic net

``` r
set.seed(45)

enet.fit = train(log_PFS ~ .,
                 data = training_data_B,
                 method = "glmnet",
                 tuneGrid = expand.grid(
                   alpha = seq(0, 1, length = 21), 
                   lambda = exp(seq(12, -5, length = 100))),
                 trControl = ctrl)
```

    ## Warning in nominalTrainWorkflow(x = x, y = y, wts = weights, info = trainInfo,
    ## : There were missing values in resampled performance measures.

``` r
enet.fit$bestTune
```

    ##    alpha   lambda
    ## 20     0 0.175982

``` r
myCol <- rainbow(25)
myPar <- list(superpose.symbol = list(col = myCol),
              superpose.line   = list(col = myCol))
plot(enet.fit, par.settings = myPar, xTrans = log)
```

![](final_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

``` r
coef(enet.fit$finalModel, enet.fit$bestTune$lambda)
```

    ## 20 x 1 sparse Matrix of class "dgCMatrix"
    ##                     s=0.175982
    ## (Intercept)        3.089679472
    ## age               -0.002552766
    ## menopause1        -0.032500199
    ## race2             -0.032939443
    ## race3             -0.054707354
    ## race4              0.068886775
    ## bmi               -0.004022470
    ## tumor_size        -0.044985437
    ## tumor_grade2       0.052428765
    ## tumor_grade3      -0.104928244
    ## lymph_nodes       -0.022886129
    ## ER1                0.153062444
    ## PR1                0.078947713
    ## HER21              0.060496309
    ## Ki67              -0.003997005
    ## stage2            -0.003552370
    ## stage3            -0.053763614
    ## surgery1          -0.048882073
    ## chemo1            -0.002566991
    ## hormonal_therapy1  0.168944911

## MARS

``` r
set.seed(45)

x_train = model.matrix(log_PFS ~ ., training_data_B)[, -1]
y_train = training_data_B$log_PFS
x_test = model.matrix(log_PFS ~ ., testing_data_B)[, -1]
y_test = testing_data_B$log_PFS

mars_grid = expand.grid(
  degree = 1:3,
  nprune = 2:15
)

mars.fit = train(
  x = x_train,
  y = y_train,
  method = "earth",
  tuneGrid = mars_grid,
  trControl = ctrl
)

ggplot(mars.fit)
```

![](final_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

``` r
mars.fit$bestTune
```

    ##   nprune degree
    ## 6      7      1

``` r
summary(mars.fit$finalModel)
```

    ## Call: earth(x=matrix[1600,19], y=c(2.389,3.383,2...), keepxy=TRUE, degree=1,
    ##             nprune=7)
    ## 
    ##                   coefficients
    ## (Intercept)         2.87246057
    ## tumor_grade3       -0.21334599
    ## ER1                 0.23307814
    ## hormonal_therapy1   0.19385835
    ## h(26.6-bmi)        -0.02596627
    ## h(bmi-26.6)        -0.02861897
    ## h(tumor_size-1)    -0.10025366
    ## 
    ## Selected 7 of 22 terms, and 5 of 19 predictors (nprune=7)
    ## Termination condition: RSq changed by less than 0.001 at 22 terms
    ## Importance: ER1, tumor_size, tumor_grade3, hormonal_therapy1, bmi, ...
    ## Number of terms at each degree of interaction: 1 6 (additive model)
    ## GCV 0.4428201    RSS 697.0456    GRSq 0.1732349    RSq 0.1855976

## GAM

``` r
set.seed(45)

gam.fit <- train(
  log_PFS ~ age + menopause + race +
    bmi + tumor_size + tumor_grade + lymph_nodes +
    ER + PR + HER2 + Ki67 + stage +
    surgery + chemo + hormonal_therapy,
  data = training_data_B,
  method = "gam",
  trControl = ctrl)

summary(gam.fit)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## .outcome ~ menopause1 + race2 + race3 + race4 + tumor_grade2 + 
    ##     tumor_grade3 + ER1 + PR1 + HER21 + stage2 + stage3 + surgery1 + 
    ##     chemo1 + hormonal_therapy1 + s(lymph_nodes) + s(tumor_size) + 
    ##     s(bmi) + s(Ki67) + s(age)
    ## 
    ## Parametric coefficients:
    ##                    Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)        2.486702   0.078618  31.630  < 2e-16 ***
    ## menopause1        -0.030545   0.048608  -0.628  0.52983    
    ## race2             -0.042657   0.045164  -0.944  0.34507    
    ## race3             -0.070904   0.054473  -1.302  0.19323    
    ## race4              0.088599   0.047353   1.871  0.06153 .  
    ## tumor_grade2       0.050377   0.047107   1.069  0.28505    
    ## tumor_grade3      -0.118700   0.065152  -1.822  0.06866 .  
    ## ER1                0.175541   0.062381   2.814  0.00495 ** 
    ## PR1                0.073065   0.039905   1.831  0.06730 .  
    ## HER21              0.072569   0.039786   1.824  0.06834 .  
    ## stage2             0.036377   0.061169   0.595  0.55213    
    ## stage3             0.077450   0.124033   0.624  0.53244    
    ## surgery1          -0.053374   0.035522  -1.503  0.13315    
    ## chemo1            -0.003504   0.037441  -0.094  0.92545    
    ## hormonal_therapy1  0.200782   0.051135   3.926 8.99e-05 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                  edf Ref.df     F  p-value    
    ## s(lymph_nodes) 1.800  2.275 4.725  0.00784 ** 
    ## s(tumor_size)  3.740  4.717 3.324  0.00602 ** 
    ## s(bmi)         3.084  3.910 6.686 3.85e-05 ***
    ## s(Ki67)        1.000  1.000 2.916  0.08788 .  
    ## s(age)         1.000  1.000 2.149  0.14284    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.196   Deviance explained = 20.9%
    ## GCV = 0.43716  Scale est. = 0.43016   n = 1600

``` r
plot(gam.fit$finalModel)
```

![](final_files/figure-gfm/unnamed-chunk-17-1.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-17-2.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-17-3.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-17-4.png)<!-- -->![](final_files/figure-gfm/unnamed-chunk-17-5.png)<!-- -->

## Compare models

Compare models using resampling.

``` r
set.seed(45)
resamp = resamples(list(lm = lm_fit,
                        lasso = lasso.fit,
                        enet = enet.fit,
                        mars = mars.fit,
                        gam = gam.fit))

summary(resamp, metric = "RMSE")
```

    ## 
    ## Call:
    ## summary.resamples(object = resamp, metric = "RMSE")
    ## 
    ## Models: lm, lasso, enet, mars, gam 
    ## Number of resamples: 10 
    ## 
    ## RMSE 
    ##            Min.   1st Qu.    Median      Mean   3rd Qu.      Max. NA's
    ## lm    0.6360764 0.6477402 0.6617524 0.6662108 0.6800074 0.7009010    0
    ## lasso 0.6347287 0.6478895 0.6613389 0.6657123 0.6786796 0.7021950    0
    ## enet  0.6360865 0.6453207 0.6642549 0.6651286 0.6761161 0.7016695    0
    ## mars  0.6351097 0.6451957 0.6701819 0.6677788 0.6859563 0.7024728    0
    ## gam   0.6267015 0.6446514 0.6654648 0.6623071 0.6834467 0.6890101    0

``` r
bwplot(resamp, metric = "RMSE")
```

![](final_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

Calculate the test error for Lasso on data B.

``` r
lasso_pred = predict(lasso.fit, newdata = testing_data_B)
lasso_rmse_B = RMSE(lasso_pred, datB$log_PFS)
lasso_rmse_B
```

    ## [1] 0.7862425
