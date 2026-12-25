///|
/// Subgroup summaries retain labels in first-appearance order.
#derive(ToJson)
pub(all) struct Subgroup {
  label : String
  analysis : Analysis
}

///|
pub extend Subgroup with ToJson::{to_json}

///|
/// The between-group Q identity uses fixed weights in every component.
/// It is descriptive; no multiplicity-adjusted or interaction p-value is claimed.
#derive(ToJson)
pub(all) struct GroupComparison {
  groups : Array[Subgroup]
  between_q : Double
  between_df : Int32
  within_q : Double
}

///|
pub extend GroupComparison with ToJson::{to_json}

///|
/// At least two groups, each with two studies, are required. Empty labels and
/// singleton groups are rejected rather than silently excluded from inference.
pub fn subgroups(
  studies : Array[Study],
  model~ : Model = PM,
  inference~ : Inference = ModifiedHK,
  alpha~ : Double = 0.05,
) -> GroupComparison raise SynthesisError {
  validate_studies(studies, 4)
  let labels : Array[String] = []
  for s in studies {
    if blank_label(s.group) {
      raise Invalid("subgroup labels must be nonempty")
    }
    let mut exists = false
    for label in labels {
      if s.group == label {
        exists = true
      }
    }
    if !exists {
      labels.push(s.group)
    }
  }
  if labels.length() < 2 {
    raise Invalid("subgroup comparison requires at least two groups")
  }
  let groups : Array[Subgroup] = []
  // Evaluate the weighted dispersion of group means directly: Q_total and
  // Q_within can round to the same double even with a nonzero group effect.
  let (_, origin, _) = pooled_centered(studies, 0.0)
  let centers : Array[Study] = []
  let mut within_q = 0.0
  for label in labels {
    let members : Array[Study] = []
    for s in studies {
      if s.group == label {
        members.push(s)
      }
    }
    validate_studies(members, 2)
    let (fit, base, offset) = pooled_centered(members, 0.0)
    centers.push(
      study(label, accurate_sum([base, -origin, offset]), fit.variance),
    )
    within_q = within_q + fit.residual_q
    groups.push({
      label,
      analysis: analyze(members, model~, inference~, alpha~),
    })
  }
  require_finite(within_q, "within-group Q")
  let between_q = fixed(centers).residual_q
  { groups, between_q, between_df: labels.length() - 1, within_q, }
}
