-- Run against the regenerated results/chemoproteomics.sqlite file.
-- Anonymous synthetic identifiers only.
-- 1. Data completeness by batch.
SELECT batch_id, COUNT(*) AS paired_rows,
       SUM(corrected_delta IS NOT NULL) AS complete_pairs
FROM measurement GROUP BY batch_id ORDER BY batch_id;

-- 2. Count tested and called interactions by held-out partition.
SELECT c.split, COUNT(*) AS interactions,
       SUM(e.p_value IS NOT NULL) AS eligible_tests,
       SUM(e.hit) AS called_hits
FROM engagement e JOIN compound c USING(compound_id)
GROUP BY c.split ORDER BY c.split;

-- 3. Descriptive response breadth for a fixed example.
SELECT p.* FROM profile p WHERE p.compound_id = 'C000';

-- 4. Report all measurements associated with a predefined artificial compound.
SELECT site_id, replicate, batch_id, control_log2, treated_log2, corrected_delta
FROM measurement WHERE compound_id='C000' ORDER BY site_id,replicate;

-- 5. Evaluate predictions against the measured response, independently of oracle.
SELECT p.model, COUNT(*) AS rows,
       AVG((p.prediction-e.mean_effect)*(p.prediction-e.mean_effect)) AS mean_squared_error
FROM prediction p JOIN engagement e USING(compound_id,site_id)
GROUP BY p.model;
