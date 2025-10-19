# ShapiroWilk

Shapiro-Wilk test for normality. It tests whether a sample comes from a normally distributed population.

## Installation

```elixir
def deps do
  [
    {:shapiro_wilk, "~> 0.1.0"}
  ]
end
```

## Key Features

- Tests samples for normality (3-5000 samples)
- Calculates the W statistic using proper Shapiro-Wilk coefficients
- Approximates p-values using Royston's method, providing good accuracy across different sample sizes
- Includes helper functions for inverse normal CDF and error function

## Usage

```elixir
ShapiroWilk.test([1.0, 2.0, 3.0, 4.0, 5.0])
# Returns: {:ok, %{statistic: 0.9639, p_value: 0.8229}}
```

## Interpretation

- W statistic: Ranges from 0 to 1, where 1 indicates perfect normality
- p-value: If p > 0.05, you typically fail to reject the null hypothesis (data appears normally distributed)

