# Mixed Golden Gate review example

These are generated random sequences for reviewing software behavior. Labels are
coordinate markers; these files do not represent functional biological constructs.
Use the `.gge` sources to retain primers and preparation declarations. The `.gb`
copies allow sequence/feature comparison in other applications.

1. Open `mixed-vector.gge`.
2. Choose Actions → Golden Gate Assembly → Insert Multiple Fragments and BsaI.
3. In Fragments, browse for **only** `mixed-direct-donor.gge` and
   `mixed-pcr-donor.gge`, in that order.
4. Use **Design assembly from selected fragments**. Select the direct donor row:
   **Prepare this fragment** should be **Digest existing Type IIS sites**. For the
   PCR donor, use **Run PCR and digest**. Use each full source without cropping.
5. Preview Product. The result should be circular, **402 bp**, with two designed
   primers. The existing vector/donor primers remain separate source records.
6. Inspect each prepared molecule. The vector and direct donor have an actual
   input and digest; only the PCR donor has a PCR product. Source maps retain
   their marker annotations, and PCR source Sequence shows raised primer tails.
7. Review the fixed overhangs, Sequence junctions and complete primer order data.
   Assemble creates an independent document. Its history should have eight nodes,
   including exactly one PCR step.
8. Open `mixed-expected-product.gge` separately to compare the exact product and
   history. The FASTA copy gives the same sequence without native metadata.
   `expected.json` records its sequence hash, length and preparation expectations.

The CGAG fusion introduced beside the PCR template remains once in the product.
This mixed mode retains selected template DNA and is not a promise of scarless
concatenation. An exact sequence match does not predict experimental yield.
