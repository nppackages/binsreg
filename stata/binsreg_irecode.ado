*! version 2.2.2 29-DEC-2026

* Generalized irecode function

program define binsreg_irecode
   version 13

   syntax varlist(max=1 numeric) [if] [in], knotmat(name) BINid(varname numeric) ///
                                            [usegtools nbins(string) pos(string) knotliston(string)]

   /* knot is a FULL knot matrix with boundaries */
   /* used internally, no error checks */

   marksample touse

   * Use the supplied partition even when gtools calculated its quantiles.
   * Text expansion of numeric values can move observations across a cut.
   confirm variable `binid'
   confirm matrix `knotmat'
   local n=rowsof(`knotmat')
   if (`n'==2) quietly replace `binid'=1 if `touse'
   else {
      * irecode accepts at most 248 cutpoints per call.
      forvalues first = 2(248)`=`n'-1' {
         local last = min(`n'-1, `first'+247)
         local cuts "`knotmat'[`first',1]"
         forvalues j = `=`first'+1'/`last' {
            local cuts "`cuts',`knotmat'[`j',1]"
         }
         quietly replace `binid' = `first'-1 + irecode(`varlist',`cuts') ///
             if `touse' & (`first'==2 | `varlist'>`knotmat'[`first'-1,1])
      }
   }
end
