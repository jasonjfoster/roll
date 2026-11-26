# roll

## Version 1.2.2

* Fixed an issue for the `p` argument in the `roll_quantile` function

* Fixed an issue for the `weights` argument in the `roll_median` and `roll_quantile` functions

* Fixed an issue for missing values in the `roll_median` and `roll_quantile` functions

* Added tests for weights and input checks

## Version 1.2.1

* Fixed an issue related to floating point arithmetic ([#51](https://github.com/jasonjfoster/roll/issues/51))

## Version 1.2.0

* Implemented efficient algorithms for `roll_median` and `roll_quantile` functions

* Fixed an issue for `weights` argument if single value ([#45](https://github.com/jasonjfoster/roll/issues/45))

## Version 1.1.7

* New `roll_crossprod` function for computing rolling and expanding cross-products of time-series data

* Restructured the C++ header files to be used by other packages

## Version 1.1.5

* Added hex sticker and improved documentation ([#27](https://github.com/jasonjfoster/roll/issues/27), [#28](https://github.com/jasonjfoster/roll/issues/28), [#30](https://github.com/jasonjfoster/roll/issues/30))

* New `roll_quantile` function for computing rolling and expanding quantiles of time-series data

    * Note: `roll_quantile` function is not calculated using an online algorithm

* Fixed an issue in the `roll_min` and `roll_max` functions ([#32](https://github.com/jasonjfoster/roll/issues/32))

## Version 1.1.4

* Fixed issues related to floating point arithmetic ([#23](https://github.com/jasonjfoster/roll/issues/23), [#24](https://github.com/jasonjfoster/roll/issues/24))

## Version 1.1.3

* Added vector support to each function ([#20](https://github.com/jasonjfoster/roll/issues/20))

* Implemented efficient algorithms for `roll_min` and `roll_max` functions

* New `roll_idxmin` and `roll_idxmax` functions for computing rolling and expanding indices of minimums and maximums, respectively, of time-series data ([#22](https://github.com/jasonjfoster/roll/issues/22))

## Version 1.1.2

* New `roll_median`, `roll_min`, `roll_max`, `roll_any`, and `roll_all` functions for computing rolling and expanding medians, minimums, maximums, any, and all, respectively, of time-series data ([#4](https://github.com/jasonjfoster/roll/issues/4), [#13](https://github.com/jasonjfoster/roll/issues/13), [#14](https://github.com/jasonjfoster/roll/issues/14))
    
    * Note: `roll_median`, `roll_min`, and `roll_max` functions are not calculated using online algorithms

## Version 1.1.1

* Added `online` argument to process observations using online algorithms by default

* `roll_lm` function now returns standard errors ([#7](https://github.com/jasonjfoster/roll/issues/7))

* Simplified checks for `width` and `min_obs` arguments ([#3](https://github.com/jasonjfoster/roll/issues/3))

* Added `y` argument to `roll_cov` and `roll_cor` functions ([#2](https://github.com/jasonjfoster/roll/issues/2))

* Deprecated less common functions (`roll_eigen`, `roll_vif`, and `roll_pcr`) and arguments (`scale` and `center` in the `roll_lm` function); also removed the `parallel_for` argument in favor of a new approach used internally

## Version 1.0.7

* New `roll_sum` and `roll_prod` functions for computing rolling and expanding sums and products, respectively, of time-series data

## Version 1.0.6

* Added `intercept` argument to `roll_lm` and `roll_pcr` functions

## Version 1.0.5

* Fixed an issue in the `src/Makevars` and `src/Makevars.win` files ([#1](https://github.com/jasonjfoster/roll/issues/1))

## Version 1.0.4

* `roll_lm` and `roll_pcr` functions have been enhanced:

    * `y` can now be a matrix or xts object with multiple dependent variables

    * Added shorthand arguments for `center` and `scale`

* New `roll_scale` function for computing rolling and expanding scaling and centering of time-series data
