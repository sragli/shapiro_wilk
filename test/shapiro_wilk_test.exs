defmodule ShapiroWilkUnitTest do
  use ExUnit.Case

  test "too small sample size returns error" do
    assert ShapiroWilk.test([1, 2]) == {:error, "Sample size must be at least 3"}
  end

  test "identical values return variance error" do
    assert ShapiroWilk.test([1, 1, 1]) ==
             {:error, "Variance is (near) zero — all values identical or numerically identical"}
  end

  test "non-numeric values return error" do
    assert ShapiroWilk.test([1, "a", 3]) == {:error, "All data values must be numeric"}
  end

  test "n=4 sample returns expected statistic and p-value" do
    assert ShapiroWilk.test([1, 2, 3, 4]) == {:ok, %{statistic: 0.999961, p_value: 0.9999}}
  end

  test "n=6 sample returns expected statistic and p-value" do
    sample = [2.1, 2.3, 2.2, 2.4, 2.5, 2.0]
    assert ShapiroWilk.test(sample) == {:ok, %{statistic: 0.998413, p_value: 0.999863}}
  end
end
