The BayesianNonparametricStatistics package has three goals: 

 1. Sampling from an SDE, with the use of the Euler-Maruyama discretisation scheme. 
 2. Implementing Gaussian processes, which we use as nonparametric priors. 
 3. Given a sample path of an SDE and a Gaussian process prior, calculate the posterior distribution. 

BayesianNonparametricStatistics works with any version of Julia 1.X. It also works with Julia 0.6 and 0.7. However, the documentation for these old Julia versions is not updated. The version for Julia 0.7 and higher requires Distributions, StatsBase, LinearAlgebra and SparseArrays.

## AbstractSamplePath

An abstract type. Has supertype Any and has SamplePath as a subtype. The user might define their own AbstractSamplePath subtypes.

## Sample paths. 

Sample paths are stored in an efficient way in a SamplePath type, which is available to the user. SamplePath is essentially implemented as follows:

```julia
struct SamplePath{S, T} <: AbstractSamplePath where {
    S<:AbstractVector{Float64}, T<:AbstractVector{Float64}}
  timeinterval::S
  samplevalues::T
end
``` 
timeinterval needs to be increasing. Use a range object for timeinterval whenever possible! 

### Constructors:
* SamplePath(t,x), where t and x are of the same length and t is the grid of time points. The samplepath has value x[k] at time t[k]. t needs to be increasing; otherwise, an ArgumentError exception is thrown.
* SamplePath(t, f), where t is again a time interval, but f is a function, evaluates to SamplePath(t, f.(t)), as above. So the value of the sample path at time t[k] is f(t[k]). f needs to be a function that takes a Float64 and returns a Float64. 

### Methods: 

* length(X::SamplePath), returns the length of X.timeinterval, which is equal to length(X.samplevalues).
* step(X::SamplePath{S}) where S<:Range{Float64}, returns step(X.timeinterval), only if timeinterval is a Range object, otherwise a method error is thrown.

### Non-exported functions:

This function is used 'under the hood': 

```julia
isstrictlyincreasing(x)
```
tests wheter x is a strictly increasing function, so x[k+1]>x[k] for every k ∈ 1:length(x)-1. 

In Julia 0.6, this function is called `isincreasing`. 

Methods:
```julia
isstrictlyincreasing(x)
isstrictlyincreasing(x::AbstractRange) = step(x) > 0
```

### SamplePath is an iterator in Julia 1.0 and higher
 
In Julia 1.X, SamplePath is an [iterator](https://docs.julialang.org/en/v1/manual/interfaces/#man-interface-iteration), which iterates through the sample values. Examples:
```julia
X = SamplePath(0.0:0.1:2, sinpi)
for value in X
    println(value)
end
```
Summing over all sample values can be done with sum:
```julia
X = SamplePath(1.0:100.0, identity)
sum(X)
```
minimum, maximum, extrema, begin and end also work:
```julia
X = SamplePath(0.0:0.1:2, identity)
println(minimum(X))
println(maximum(X))
println(extrema(X))
println(X[begin])
println(X[end])
```
but also statistics functions like `mean` and `median` can be applied to _X_.

Reverse iteration (from the last to the first value) is possible with Iterators.Reverse:
```julia
X = SamplePath(0.0:0.1:2, identity)
[value for value in Iterators.Reverse(X)]
```

### Plotting of SamplePath objects.

In the description below, X is a SamplePath object. 

```julia
using Plots
plot(X.timeinterval, X.samplevalues)
```

### Example

The following plots the function sin(2πx) on [0,1] using SamplePath:
```julia
using BayesianNonparametricStatistics, Plots
timeinterval = 0.0:0.001:1.0
values = map(x->sinpi(2x), timeinterval)
X = SamplePath(timeinterval, values)
plot(X.timeinterval, X.samplevalues)
```

## Statistical models: AbstractModel and SDEModel.

Specify the model for the data as a concrete subtype of AbstractModel, which is an abstract type available to the user.
 
```julia
abstract type AbstractModel end
```
AbstractModel has supertype Any and subtype SDEModel, which is basically implemented as follows:

```julia
struct SDEModel{T} <: AbstractModel where T<:Union{Float64, <:Function}
    σ::T
    beginvalue::Float64
    endtime::Float64
    Δ::Float64
end
```

It is a model for all diffusions X=(X_t:t∈[0,endtime]) discretised with precision Δ, satisfying the SDE dX_t=b(X_t)dt+σ(X_t)dW_t, with begin value X_0=beginvalue, where σ is assumed to be a known diffusion, which might be a subtype of Function (taking a Float64 and returning a Float64), or a Float64. σ is assumed to be time-independent, and the laws of X, for the different b under consideration, are considered equivalent. We presume that Δ is so tiny that the discretised sample path is a good approximation of the continuous sample path, so that Girsanov's formula applies. 

## Sampling from a stochastic differential equation (SDE). 

BayesianNonparametricStatistics.jl provides tools to sample from an SDE dX_t=b(X_t)+σ(X_t)dW_t, with both b and σ time-independent. First of all, you need to specify the model as in the previous section, which determines the family of likelihoods. Next, we specify the drift function together with the model in the SDE type, which is implemented in BayesianNonparametricStatistics.jl as follows
```julia
struct SDE{S, T} <: AbstractSDE where {S<:Function, T<:SDEModel}
  b::S
  model::T
end
```

The base function Base.rand is extended to SDE objects. It generates a SamplePath object with timeinterval 0.0:Δ:endtime, approximately satisfying the SDE (using the Euler–Maruyama method), with samplevalues[1]=beginvalue.

### Example 

The following code plots a solution to dX_t=sin(2πX_t)dt+dW_t on the time interval [0,10]:
```julia
using BayesianNonparametricStatistics, Plots
model = SDEModel(1.0, 0.0, 10.0, 0.01)
sde = SDE(x->sinpi(2x), model)
X = rand(sde)
plot(X.timeinterval, X.samplevalues)
```

### AbstractSDE

The user might want to implement their SDE type as a subtype of AbstractSDE. 

```julia
abstract type AbstractSDE end
```

### Non-exported function:

This function is used 'under the hood': 
```julia
calculatenextsamplevalue
```
It is used in __rand(sde::SDE)__ to calculate the next sample value with the [Euler–Maruyama method](https://en.wikipedia.org/wiki/Euler–Maruyama_method).
Methods:
```julia
calculatenextsamplevalue(prevXval, b, model::SDEModel{<:Number}, BMincrement)
calculatenextsamplevalue(prevXval, b, model, BMincrement)
```

## Gaussian vector

The use of GaussianVector is deprecated. Use MvNormal and MvNormalCanon from the [Distributions](https://juliastats.org/Distributions.jl/latest/multivariate/#Distributions.MvNormal) package instead. 

The software implements GaussianVector essentially as 
```julia
struct GaussianVector{R<:AbstractArray{Float64, 1}, S<:AbstractArray{Float64}, 
    T<:AbstractArray{Float64}}
  mean::R
  Σ::S
  var::T
  length::Int
  numberofGaussians::Int
end 
```

and represents a d-variate normal vector (d = length(mean)), which is defined as the sum 

```julia
mean + Σ * x, 
```
where the mean is the mean, Σ is a d×e matrix, and x is an e-dimensional standard normal vector. Thus the covariance matrix of __mean + Σ * x__ is __var=Σ * Σ'__. Hence the distribution is non-degenerated if and only if var is invertible.

### Constructors

```julia
GaussianVector(mean::R, Σ::S) where {R<:AbstractArray{Float64, 1}, S<:AbstractArray{Float64}}
GaussianVector(Σ::T) where T<:AbstractArray{Float64} = GaussianVector(spzeros(size(Σ,1)), Σ)
```
The last function evaluates to __GaussianVector(spzeros(size(Σ,1)), Σ)__, a Gaussian vector with zero mean. 

### Methods

```julia
rand(d::GaussianVector) = d.mean + d.Σ * randn((d.numberofGaussians, 1))
mean(d::GaussianVector) = d.mean
cov(d::GaussianVector) = var(d::GaussianVector) = d.var 
invcov(d::GaussianVector) # Inverse covariance, returns a positive definite matrix.
length(d::GaussianVector) = d.length
scaleGV(d::T, scale::Float64) where {T<:GaussianVector} = GaussianVector(scale * d.mean, scale * d.Σ)
```


## Gaussian processes

In BayesianNonparametricStatistics.jl Gaussian processes are implemented as a random function expansion in a specific basis where the coefficients have a multivariate normal distribution (defined as subtypes of [AbstractMvNormal](https://juliastats.org/Distributions.jl/latest/multivariate/#Distributions.MvNormal) from the Distributions package, or implemented as a GaussianVector-type). There are two types to define Gaussian processes, GaussianProcess and FaberSchauderExpansionWithGaussianCoefficients, both subtypes of AbstractGaussianProcess, the simplest of them is GaussianProcess. 

GaussianProcess is essentially defined as 

```julia
struct GaussianProcess{S, T} <: AbstractGaussianProcess where {
    S<:AbstractVector{U} where U<:Function, T<:Union{AbstractMvNormal,GaussianVector}}
  basis::S
  distribution::T
end
```

The basis and the length of the distribution need to be the same. The coefficients may be dependent, which needs be specified in distribution.

### Example 

```julia
using BayesianNonparametricStatistics, LinearAlgebra
distribution = GaussianVector(diagm([k^(-1.0) for k in 1.0:10.0]))
Π = GaussianProcess([fourier(k) for k in 1:10], distribution)
f = rand(Π)
```

or with Distributions:
```julia
using BayesianNonparametricStatistics, Distributions
distribution = MvNormal([k^(-1.0) for k in 1.0:10.0])
Π = GaussianProcess([fourier(k) for k in 1:10], distribution)
f = rand(Π)
```
stores a Gaussian process as an expansion of ten Fourier basis functions, with independent Gaussian coefficients, with variances k^(-2.0) (and mean zero). 

```julia
f = rand(Π)
```
samples a random function from Π, which is a basis expansion with normally distributed coefficients, specified by Π.distribution.

Thus 

```julia
using Plots
plot()
x = 0.0:0.01:1.0
for k in 1:5
  f = rand(Π)
  y = f.(x)
  plot!(x,y,show=true)
end 
```
plots five independent draws from the Gaussian process Π. 

### Bases

The package implements two bases: The Fourier basis and the Faber-Schauder basis. 

For any Int64 k ≥ 0, 

```julia
fourier(k)
```
returns a function which implements, ϕ_0≡1, and for k≥1, ϕ_k(x)=sqrt(2)sin((k+1)π*x), when k is odd, and ϕ_k(x)=sqrt(2)cos(k*x), when k is even (so ϕ_k≡1). 

The Faber-Schauder basis is implemented with two functions: 

```julia
faberschauderone(x::Float64)
```
implements the first Faber-Schauder basis function ψ_1, defined by ψ_1(x)=1-2x for 0≤x≤1/2 and
-1+2x for 0.5≤x≤1, and is 1-periodically extended to all x∈R. The user may use this basis function to implement periodic functions which are nonzero at 0.0 and 1.0. 

For Int64 j, k, j≥0 and 1≤k≤2^j,

```julia
faberschauder(j,k)
```
returns a function which implements the Faber-Schauder function ψ_{j,k} with index (j,k) defined defined on [0,1] as 2^(j+1)(x-(k-1)2^(-j)) on
(k-1)2^(-j)≤x≤(2k-1)2^(-j-1) and 1 - 2^(j+1)(x-(2k-1)2^(-j-1)) on
[(2k-1)2^(-j-1), k2^(-j)] and zero outside these intervals, and then one-periodically extended. We call j the level of Faber-Schauder basis function ψ_{j,k}. The level of ψ_1 is 0. Hence level zero has two basis functions, and level j, j≥1, has 2^j basis functions. 
### Example
```julia
using BayesianNonparametricStatistics, Plots
j=3
x=0.0:0.001:1.0
plot()
for k in 1:2^j
    y = faberschauder(j,k).(x)
    plot!(x,y, show=true)
end
```
plots all Faber-Schauder functions of level 3.

#### Warning

Note the difference between faberschauderone and faberschauder. The first takes Float64 and returns Float64, the second takes a pair j, k Int64, j≥0 and 1≤k≤2^j and returns a function, which in turn takes a Float64 and returns a Float64.

### FaberSchauderExpansionWithGaussianCoefficients

The user could implement a Gaussian process with Faber-Schauder basis functions with GaussianProcess. However, for posterior computations, GaussianProcess won't make use of the sparsity structure of Faber-Schauder functions. Therefore we recommend using a FaberSchauderExpansionWithGaussianCoefficients object when using a Faber-Schauder basis. 

The FaberSchauderExpansionWithGaussianCoefficients is essentially defined as follows
```julia
struct FaberSchauderExpansionWithGaussianCoefficients{T} <:
         AbstractGaussianProcess where T<:Union{AbstractMvNormal, GaussianVector}
     higestlevel::Int64
     basis::Vector{Function}
     leftboundssupport::Vector{Float64}
     rightboundssupport::Vector{Float64}
     distribution::T
end
```

However, the user is not allowed to set the basis, leftboundssupport and rightboundssupport. Naturally, the basis is the Faber-Schauder basis, and leftboundssupport and rightboundssupport are calculated with 
```julia
calculateboundssupport(higestlevel::Int)
```

(not exported). The length of the distribution needs to be equal to the number of basis functions, which is equal to 2^(higestlevel+1). FaberSchauderExpansionWithGaussianCoefficients uses all basis functions defined by faberschauderone and faberschauder(j,k), of level j up to and including level higestlevel ≥ 0. The basis function basis[k] has support in the interval [leftboundssupport[k], rightboundssupport[k]].  

#### Constructors

```julia
FaberSchauderExpansionWithGaussianCoefficients(higestlevel::Int64,
             distribution::T) where {T<:Union{AbstractMvNormal,GaussianVector}}
```
The length of distribution (calculated with length(distribution)) needs to be equal to 2^(higestlevel+1). 

The constructor
```julia
FaberSchauderExpansionWithGaussianCoefficients(
        standarddeviationsperlevel::AbstractArray{Float64})
```
constructs a FaberSchauderExpansionWithGaussianCoefficients object with higestlevel length(inversevariancesperlevel)-1 (we start with level 0). All coefficients are independent and normally distributed, with mean zero a standard deviation at level j equal to inversevariancesperlevel[j+1] (again, because we start at level zero).

### AbstractGaussianProcess 

AbstractGaussianProcess is an abstract type, has Any as supertype and GaussianProcess and FaberSchauderExpansionWithGaussianCoefficients as subtypes. The user might want to define their own AbstractGaussianProcess subtypes.

```julia
abstract type AbstractGaussianProcess end
```

### Methods:

```julia
rand(Π::AbstractGaussianProcess)
```
Extends `Base.rand` to `AbstractGaussianProcess` subtypes. Returns a function, which takes a `Float64`  and returns a `Float64`. 
```julia
mean(Π::AbstractGaussianProcess)
```
Extends Distributions.mean to AbstractGaussianProcess objects. It returns the mean of the Gaussian process, represented as a subtype of Function. 
```julia
length(Π::AbstractGaussianProcess)
```
Extends Base.length to AbstractGaussianProcess objects. Returns the length(Π.basis), which is equal to length(Π.distribution). 
Methods:
```julia
length(Π::AbstractGaussianProcess)=length(Π.basis)
length(Π::FaberSchauderExpansionWithGaussianCoefficients) = 2^(Π.higestlevel+1)
```




### Non-exported functions:

```julia
sumoffunctions(vectoroffunctions::AbstractArray{<:Function},
    vectorofscalars::AbstractArray{<:Number})
```
Returns the function `x-> sum(vectorofscalars[k]*vectoroffunctions[k\](x) for k in 1:length(vectoroffunctions))`.
Throws an error when the lengths of vectoroffunctions and vectorofscalars are not equal. 
```julia
calculateboundssupport(higestlevel::Int)
```
Returns a tuple of two Float64 vectors of length 2^(higestlevel+1)
where the i-th element of the first vector is the left bound of the 
support of the i-th Faber-Schauder basis function and the i-th 
element of the second vector is the right bound of the support of 
i-th Faber-Schauder basis function.

```julia
createFaberSchauderBasisUpToLevelHigestLevel(higestlevel::Int)
```
Creates Faber-Schauder basis up to level higestlevel. Returns a 
Vector{Function} type of length 2^(higestlevel+1). The first element 
of the vector is faberschauderone, and the 2^j+k-th element is 
faberschauder(j,k), with 0≤j≤higestlevel and 1≤k≤2^j. 

```julia
createvectorofstandarddeviationsfromstandarddeviationsperlevel(standarddeviationsperlevel::AbstractArray{Float64})
```
Calculates a vector of standard deviations for all basis functions, up to level length(standarddeviationsperlevel)-1 (because we start at level 0), where basis function i gets standard deviation 
standarddeviationsperlevel[ℓ+1] if ℓ is the level of i.

## Calculate the posterior of a diffusion with a Gaussian process prior.

### Steps: 

1. Store your data in a SamplePath object _X_.
1. Save the diffusion in σ (alternatively one could use an SDEModel object).
1. Store your prior as a GaussianProcess or FaberSchauderExpansionWithGaussianCoefficients object _Π_. 
1. Calculate the posterior with _postΠ = calculateposterior(Π, X, σ)_. _calculateposterior_ stores the posterior as a Gaussian process, of the same type as _Π_.

_f = rand(postΠ)_ will draw a random function from the posterior. For example 

```julia
using Plots 
x = 0.0:0.001:1.0
y = f.(x)
plot(x,y)
``` 
will plot _f_. 

### Example with Faber-Schauder basis functions:

The following code generates data _X_ from the SDE dX_t=sin(2πX_t)dt+dW_t, then calculates the posterior, which is stored again as a Gaussian process, and then five draws from the posterior are drawn.

```julia
using BayesianNonparametricStatistics, Plots
model = SDEModel(1.0, 0.0, 10000.0, 0.01)
sde = SDE(x->sinpi(2*x), model)
X = rand(sde)
Π = FaberSchauderExpansionWithGaussianCoefficients([2.0^(-j) for j in 0:5])
model = SDEModel(1.0, 0.0, 10.0, 0.01)
postΠ = calculateposterior(Π, X, 1.0)
# or postΠ = calculateposterior(Π, X, model)
x=0.0:0.01:1.0
plot()
for k in 1:5
    f = rand(postΠ)
    plot!(x, f.(x),show=true)
end

```

### Example with Fourier functions

The following code generates data _X_ from the SDE dX_t=sin(2πX_t)dt+dW_t, then calculates the posterior, stored as a GaussianProcess object, and then five draws from the posterior as drawn.

```julia
using BayesianNonparametricStatistics, Plots, Distributions
model = SDEModel(1.0, 0.0, 10000.0, 0.1)
sde = SDE(x->sinpi(2*x), model)
X = rand(sde)
distribution = MvNormal([k^(-1.0) for k in 1.0:50.0])
Π = GaussianProcess([fourier(k) for k in 1:50], distribution)
postΠ = calculateposterior(Π, X, 1.0)
# or postΠ = calculateposterior(Π, X, model)
x=0.0:0.01:1.0
plot()
for k in 1:10
    f = rand(postΠ)
    plot!(x, f.(x),show=true)
end

```

### Methods

```julia
calculateposterior(Π, X, σ)
calculateposterior(Π, X, model)
```

### Internal, non-exported functions

```julia
calculatedependentfaberschauderfunctions(higestlevel::Int64)
```

Calculates which Faber-Schauder functions (ψ_i,ψ_j) have essential overlapping
support, i≤j. All other combinations (ψ_i, ψ_j), i≤j, have essential
nonoverlapping support and hence int_0^T ψ_i(X_t)ψ_j(X_t)dt=0, which we use in
calculategirsanovmatrix.

Returns a triple (lengthvectors, rowindices, columnindices) where `
lengthvectors == length(rowindices) == length(columnindices)
`, and for i in 1:lengthvectors (ψ_rowindices[i],ψ_columnindices[i]) have
essentially overlapping support. For all i, rowindices[i] ≤ columnindices[i].

```julia
calculategirsanovmatrixelement
```
Calculates girsanovmatrix element defined by int_0^T ψ_a(X_t)ψ_b(X_t)/(σ^2(X_t)) dt. 
Methods:
```julia
calculategirsanovmatrixelement(ψ1Xt, ψ2Xt, σ, Δt)
calculategirsanovmatrixelement(samplevalueindices1, samplevalueindices2, ψ1Xt, ψ2Xt, σ, Δt)
```
Where Δt are the time step(s) and  ψ1Xt, ψ2Xt are the vectors of X evaluated in the basis functions. When `samplevalueindices1[i]==0`, then `ψ1Xt[i]==0`. Similar for `samplevalueindices2` and `ψ2Xt`. 
```julia
calculateΔt(timeinterval::AbstractRange{Float64}) = step(timeinterval)
calculateΔt(timeinterval::AbstractArray{Float64}) = timeinterval[2:end] -
        timeinterval[1:end-1]
```
Calculated Δt, returns a Float64 when timeinterval is a range object, and
otherwise, the increments of the timeinterval vector.

```julia
calculategirsanovmatrix
```
Calculates the Girsanov matrix. In case of a
FaberSchauderExpansionWithGaussianCoefficients-object calculategirsanovmatrix will make use of the
sparsity structure of the Faber-Schauder basis (via `samplevalueindices`).
Methods:
```julia
calculategirsanovmatrix(sizesquarematrix, timeinterval, ψXt, σXt)
calculategirsanovmatrix(Π, samplevalueindices, timeinterval, ψXt, σXt)
```

```julia
calculategirsanovvectorelement
```
Calculates the kth Girsanov vector element int_0^T ψ_k(X_t)/(σ^2(X_t)) dX_t,
where ψ_k is the kth basis function and T is the end time. In case of a FaberSchauderExpansionWithGaussianCoefficients-object calculategirsanovvectorelement will make use of the sparsity structure of the Faber-Schauder basis (via `samplevalueindices`).
Methods:
```julia
calculategirsanovvectorelement(ΔXt, ψXt, σXt)
calculategirsanovvectorelement(samplevalueindices, ΔXt, ψXt, σXt)
```

```julia
calculategirsanovvector
```
Calculates the Girsanov vector. In case of a FaberSchauderExpansionWithGaussianCoefficients-object calculategirsanovvector will make use of the sparsity structure of the Faber-Schauder basis (via `samplevalueindices`).
Methods:
```julia
calculategirsanovvector(lengthvector, samplevalues, ψXt, σXt)
calculategirsanovvector(lengthvector, samplevalueindices, samplevalues, ψXt, σXt)
```

```julia
calculateσXt(σ::Float64, v::AbstractArray{Float64}) = σ
calculateσXt(σ::Function, v::AbstractArray{Float64}) = σ.(v)
```
evaluates the sample path in σ.