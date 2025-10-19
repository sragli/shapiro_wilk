defmodule ShapiroWilk do
  @moduledoc """
  Shapiro-Wilk test using Royston's expanded approximation for coefficients and p-values.
  """

  @min_n 3
  @max_n 5000

  @type sample() :: [number()]
  @type statistic_result() ::
          {:ok, %{statistic: float(), p_value: float()}} | {:error, String.t()}

  @doc """
  Performs the Shapiro-Wilk test on `data` (list of numbers).

  Returns `{:ok, %{statistic: w, p_value: p}}` or `{:error, reason}`.
  """
  @spec test(sample()) :: statistic_result()
  def test(data) when is_list(data) do
    n = Enum.count(data)

    cond do
      n < @min_n -> {:error, "Sample size must be at least #{@min_n}"}
      n > @max_n -> {:error, "Sample size must not exceed #{@max_n}"}
      not Enum.all?(data, &is_number/1) -> {:error, "All data values must be numeric"}
      true -> do_test(data, n)
    end
  end

  @spec do_test(sample(), non_neg_integer()) :: statistic_result()
  defp do_test(data, n) do
    # ensure numeric values are floats for calculations
    sorted = data |> Enum.map(&:erlang.float/1) |> Enum.sort()
    mean = Enum.sum(sorted) / n

    ss =
      Enum.reduce(sorted, 0.0, fn x, acc ->
        d = x - mean
        acc + d * d
      end)

    if ss < 1.0e-12 do
      {:error, "Variance is (near) zero — all values identical or numerically identical"}
    else
      k = div(n, 2)
      m = m_values(n)
      a_map = a_coefficients(m, n)

      b =
        Enum.reduce(0..(k - 1), 0.0, fn i, acc ->
          a = Map.get(a_map, i, 0.0)
          x_high = Enum.at(sorted, n - 1 - i)
          x_low = Enum.at(sorted, i)
          acc + a * (x_high - x_low)
        end)

      w = b * b / ss

      w =
        cond do
          w < 0.0 -> 0.0
          w > 1.0 -> 1.0
          true -> w
        end

      p = p_value_from_w(w, n)
      {:ok, %{statistic: Float.round(w, 6), p_value: Float.round(p, 6)}}
    end
  rescue
    e -> {:error, "Calculation error: #{Exception.message(e)}"}
  end

  # m-values (Blom's approx), stored with 0-based keys
  @spec m_values(pos_integer()) :: %{non_neg_integer() => float()}
  defp m_values(n) do
    1..n
    |> Enum.map(fn i ->
      p = (i - 0.375) / (n + 0.25)
      {i - 1, inverse_normal_cdf(p)}
    end)
    |> Map.new()
  end

  # Compute a-coefficients using Royston-style polynomial approximations.
  @spec a_coefficients(%{integer() => float()}, pos_integer()) :: %{non_neg_integer() => float()}
  defp a_coefficients(m_map, n) do
    k = div(n, 2)

    # sum m_i^2
    m_sum_sq =
      0..(n - 1)
      |> Enum.reduce(0.0, fn i, acc ->
        m = Map.get(m_map, i, 0.0)
        acc + m * m
      end)

    get_m = fn idx -> Map.get(m_map, idx, 0.0) end

    # polynomial coefficient arrays (from Royston implementations / community summaries)
    p1 = [-2.706056, 4.434685, -2.071190, -0.147981, 0.221157]
    p2 = [-3.582633, 5.682633, -1.752461, -0.293762, 0.042981]

    cN = if m_sum_sq > 0.0, do: get_m.(n - 1) / :math.sqrt(m_sum_sq), else: 0.0
    cN1 = if m_sum_sq > 0.0, do: get_m.(n - 2) / :math.sqrt(m_sum_sq), else: 0.0

    u = 1.0 / :math.sqrt(n)

    a_n_est =
      Enum.with_index(p1)
      |> Enum.reduce(0.0, fn {coef, idx}, acc ->
        acc + coef * :math.pow(u, 5 - idx)
      end)
      |> Kernel.+(cN)

    a_n1_est =
      Enum.with_index(p2)
      |> Enum.reduce(0.0, fn {coef, idx}, acc ->
        acc + coef * :math.pow(u, 5 - idx)
      end)
      |> Kernel.+(cN1)

    a_n_est = clamp(a_n_est, -1.0, 1.0)
    a_n1_est = clamp(a_n1_est, -1.0, 1.0)

    # Determine phi for inner coefficient scaling
    phi =
      if n <= 5 do
        m_n = get_m.(n - 1)
        denom = 1.0 - 2.0 * (a_n_est * a_n_est)
        if abs(denom) < 1.0e-12, do: 1.0, else: (m_sum_sq - 2.0 * (m_n * m_n)) / denom
      else
        m_n = get_m.(n - 1)
        m_n1 = get_m.(n - 2)
        denom = 1.0 - 2.0 * (a_n_est * a_n_est) - 2.0 * (a_n1_est * a_n1_est)

        if abs(denom) < 1.0e-12,
          do: 1.0,
          else: (m_sum_sq - 2.0 * (m_n * m_n) - 2.0 * (m_n1 * m_n1)) / denom
      end

    phi = if phi <= 0.0, do: 1.0, else: phi
    sqrt_phi = :math.sqrt(phi)

    final_map =
      Enum.reduce(0..(k - 1), %{}, fn i, acc ->
        a_val =
          cond do
            i == 0 -> a_n_est
            i == 1 and n >= 6 -> a_n1_est
            true -> get_m.(n - 1 - i) / sqrt_phi
          end

        Map.put(acc, i, a_val)
      end)

    # Build full a vector (antisymmetric), normalize, and return the first k coefficients.
    full_a =
      Enum.reduce(0..(n - 1), %{}, fn idx, acc ->
        cond do
          idx < k ->
            Map.put(acc, idx, Map.get(final_map, idx, 0.0))

          idx >= n - k ->
            mirror_idx = n - 1 - idx
            val = Map.get(final_map, mirror_idx, 0.0)
            Map.put(acc, idx, -val)

          true ->
            Map.put(acc, idx, 0.0)
        end
      end)

    norm =
      full_a
      |> Enum.reduce(0.0, fn {_i, av}, acc -> acc + av * av end)
      |> :math.sqrt()

    if norm <= 0.0 do
      Map.new(0..(k - 1), fn i -> {i, 0.0} end)
    else
      0..(k - 1)
      |> Enum.map(fn i ->
        scaled = Map.get(final_map, i, 0.0) / norm
        {i, scaled}
      end)
      |> Map.new()
    end
  end

  # p-value computation following Royston approximations.
  @spec p_value_from_w(float(), pos_integer()) :: float()
  defp p_value_from_w(w, n) do
    w = clamp(w, 1.0e-12, 1.0 - 1.0e-12)

    cond do
      n < 4 ->
        0.5

      n >= 4 and n <= 11 ->
        gamma = 0.459 * n - 2.273

        g =
          try do
            -:math.log(gamma - :math.log(1.0 - w))
          rescue
            _ -> -:math.log(max(1.0e-12, gamma - :math.log(1.0 - w)))
          end

        mu = -0.0006714 * n * n * n + 0.025054 * n * n - 0.39978 * n + 0.5440
        sigma = :math.exp(-0.0020322 * n * n * n + 0.062767 * n * n - 0.77857 * n + 1.3822)
        z = (g - mu) / sigma
        clamp(1.0 - normal_cdf(z), 1.0e-12, 1.0 - 1.0e-12)

      true ->
        g = :math.log(1.0 - w)
        ln_n = :math.log(n * 1.0)
        mu = -1.5861 - 0.31082 * ln_n - 0.083751 * ln_n * ln_n + 0.0038915 * ln_n * ln_n * ln_n
        sigma = :math.exp(-0.4803 - 0.082676 * ln_n + 0.0030302 * ln_n * ln_n)
        z = (g - mu) / sigma
        clamp(1.0 - normal_cdf(z), 1.0e-12, 1.0 - 1.0e-12)
    end
  end

  # Inverse normal CDF (Moro / Beasley-Springer style)
  @spec inverse_normal_cdf(float()) :: float()
  defp inverse_normal_cdf(p) when p <= 0.0, do: -10.0

  defp inverse_normal_cdf(p) when p >= 1.0, do: 10.0

  defp inverse_normal_cdf(p) do
    q = p - 0.5

    if abs(q) <= 0.425 do
      r = 0.180625 - q * q

      num =
        ((
           ((
              (2509.0809287301227 * r + 33430.575583588128) * r
              +42313.30670160091
            ) * r + 26888.34427370799) * r

           +6872.657962535162
         ) * r + 627.8209579879142) * r + 42.50340268292395

      den =
        ((
           ((
              (5226.495278852854 * r + 28729.08573572194) * r
              +39307.89580009271
            ) * r + 21213.794301586596) * r

           +5394.196021424751
         ) * r + 687.1870074920579) * r + 42.31333070160091

      q * (num / den)
    else
      r = if q < 0.0, do: p, else: 1.0 - p
      r = :math.sqrt(-:math.log(r))

      result =
        if r <= 5.0 do
          r = r - 1.6

          num =
            ((
               ((
                  (0.0007745450142783414 * r + 0.022723844989269184) * r
                  +0.2417807251774506
                ) * r + 1.2704582524523684) * r

               +3.6478483247632046
             ) * r + 5.769497221460691) * r + 4.630337846156545

          den =
            ((
               ((
                  (1.0507500716444168e-9 * r + 0.0005475938084995345) * r
                  +0.015198666563616457
                ) * r + 0.14810397642748007) * r

               +0.6897673349851000
             ) * r + 1.6763848301838038) * r + 2.0531916266377588

          num / den
        else
          r = r - 5.0

          num =
            ((
               ((
                  (2.0103343992922881e-7 * r + 2.7115555687434876e-5) * r
                  +0.0012426609473880784
                ) * r + 0.026532189526576124) * r

               +0.29656057182850483
             ) * r + 1.7848265399172913) * r + 5.463784911164114

          den =
            ((
               ((
                  (2.0442631033899398e-15 * r + 1.4215117583164459e-7) * r
                  +1.8463183175100547e-5
                ) * r + 0.0007868691311456133) * r

               +0.014875360128506149
             ) * r + 0.1369298809227358) * r + 0.5998322065558879

          num / den
        end

      if q < 0.0, do: -result, else: result
    end
  end

  @spec normal_cdf(float()) :: float()
  defp normal_cdf(x), do: 0.5 * (1.0 + erf(x / :math.sqrt(2.0)))

  @spec erf(float()) :: float()
  defp erf(x) do
    sign = if x < 0.0, do: -1.0, else: 1.0
    x = abs(x)
    a1 = 0.254829592
    a2 = -0.284496736
    a3 = 1.421413741
    a4 = -1.453152027
    a5 = 1.061405429
    p = 0.3275911
    t = 1.0 / (1.0 + p * x)
    y = 1.0 - ((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t * :math.exp(-x * x)
    sign * y
  end

  @spec clamp(number(), number(), number()) :: number()
  defp clamp(v, lo, hi) when is_number(v) do
    cond do
      v != v -> lo
      v < lo -> lo
      v > hi -> hi
      true -> v
    end
  end
end
