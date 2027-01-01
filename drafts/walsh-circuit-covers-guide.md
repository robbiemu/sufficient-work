# A circuit before midnight

*Robert Thomas Collins · Sufficient Work · 1 January 2027*

How few entries of a table can we get away with reading? That question took us into matroid theory. Less than five minutes before midnight on New Year’s Eve, our project recorded a counterexample to a conjecture about two bases.

Can two disjoint bases always be arranged in an alternating path that covers every circuit in their union? **No.** GPT-6.3 Astra in Codex found an example with 16,384 vectors per side. GPT-6 used both sums and differences to get 2,048. ChatGPT 6.3 Pro showed that the first 1,609 rows and columns suffice.

![Project records in Eastern time. Collins’s signing question was recorded on November 30, 2026 at 10:12:10 a.m. On December 31 the observation graph and Astra’s link to matroids were recorded at 11:53:09 p.m. The examples of ranks 16,384 and 2,048 and their review were recorded at 11:55:23 p.m. On January 1, 2027 research paused at 12:14:24 a.m. and commit 985a3f6e followed at 7:45:45 a.m. That morning ChatGPT 6.3 Pro reduced the rank to 1,609. The review of the Lean proof for every rank from 1,609 was recorded at 9:25:02 a.m.](walsh-circuit-covers-figures/01-midnight.png)

**One column, one arrow.** Read down a column. Each row gives one coordinate of the tip, measured along its own axis. A 4×4 table gives four arrows in four dimensions (4D). An 8×8 table gives eight arrows in eight dimensions. The rule works at any size.

**A simplification for the picture.** We’ll use the first two rows of the first two columns to draw a circuit in two dimensions (2D). To see whether two routes that meet on paper really meet in 4D, we’ll check the other two rows.

*Records · [Observation graph][graph] · [Counterexample][result] · [Review][audit] · [Pause][pause] · [Commit][commit]*

## The green cells move

**How few cells must we check?** We know the original table. Before we see the input, we place eight dots. In the changed copy, we check only those cells.

**Read across each row.** At a +, keep the blue input above it. At a −, reverse its sign. Add the four numbers to get the brown output on the right.

**What changes?** Imagine adding to each cell its row’s output times its column’s input. The cell changes exactly when both numbers are nonzero. We color it green.

![Three copies of the same sign table with the same eight dots. We watch rows 0 and 2 in the first two columns and rows 1 and 3 in the last two. Input A, (1, 1, 0, 0), gives (2, 0, 2, 0). We catch all four changes. Input B, (1, −1, 0, 0), gives (0, 2, 0, 2). We miss all four. Input C, (1, 2, 0, 0), gives (3, −1, 3, −1). We catch four of eight. In A the top row changes by (2, 2, 0, 0) because we multiply each input by 2.](walsh-circuit-covers-figures/01a-changes.png)

**The dots stay fixed.** In A we catch all four changes. In B we switch the second input from 1 to −1. All four green cells move off the dots.

**Now compare A and C.** Double the second input without changing its sign. In the second row, 1 − 1 = 0 becomes 1 − 2 = −1. Every row now has two green cells.

**One dot on green is enough.** We watched two cells in every row and column and still missed B. Could a different choice of two fixed cells per column catch a change for **every nonzero input**?

*A circuit before midnight · The same table with three different inputs*

## Where would you look?

In Hadamard signing, we flip whole columns of +1s and −1s to keep the outputs small for several inputs at once. Can we choose the flips without reading every cell? That question led us to the simpler test on page 2.

![In the full 4D table, the input (1, 1, 0, 0) adds columns 0 and 1 to give (2, 0, 2, 0). The four green cells mark nonzero inputs meeting nonzero outputs. Below the line is a 2D simplification for illustration. The four signs outlined in blue form a two-by-two example. Its columns point right and up, then right and down. Following the arrows in turn gives two steps right.](walsh-circuit-covers-figures/02-table.png)

**Return to input A.** The two 1s in (1, 1, 0, 0) tell us to add columns 0 and 1. The same four cells turn green. We’ll set the dots aside for a moment to see what the columns look like as arrows.

**Read down each blue box.** Take one step right (+) or left (−), then one up (+) or down (−). Draw **one arrow** from start to finish. The arrows have the same length but point in different directions.

**Add the arrows.** Start the second at the tip of the first. Up and down cancel. Both rightward steps count. The drawing shows **(2, 0)**. The full sum is **(2, 0, 2, 0)**.

*The original question · [Hadamard signing][hs] · [The fixed list of observations][observation]*

## Three arrows make a circuit

**Stay with the 2D simplification.** The blue arrows **L0** and **L1** have different tips. Try two brown arrows. **R0 = (1, 0)** goes one step right. **R1 = (0, 1)** goes one step up. Can the two brown steps reach the tip of L0?

![The blue arrows L0 and L1 end at (1, 1) and (1, −1). The brown arrows R0 and R1 are single steps right and up. In a separate picture, blue L0 alone and brown R0 followed by R1 reach the same point (1, 1). The path joins L0, R0, L1 and R1 in order, alternating blue and brown. The same path covers the circuit of L0, R0 and R1 because L0 and R0 are neighbors.](walsh-circuit-covers-figures/03-arrows.png)

**Yes.** Go right, then up. Both routes reach (1, 1). In this picture, **L0 = R0 + R1**.

The blue arrows are **independent**. You can’t turn one into the other by stretching, shrinking or reversing it. With both, you can reach any point by taking steps of any size in either direction. That makes them a **basis**. The brown arrows form another.

The equation shows that the three arrows are **dependent**. Any two are independent, so the three form a **circuit**. A matroid records which sets are independent.

A **path** joins distinct labels in a line. An **alternating path** switches between the two bases at every step. Our proof permits paths that omit labels.

The path **covers a circuit** when two labels from that circuit sit side by side.

*The question · [Bérczi and Schwarcz, Conjecture 2][bs] · [Research group, Conjecture 1][problem]*

## A watched cell is an edge

**Back in 4D.** Read the last two signs of column 0. Each gives a +1 along a new axis, so **L0 = (1, 1, 1, 1)**. The two brown steps move only along the first two axes, so **R0 + R1 = (1, 1, 0, 0)**. We need R2 and R3 as well to reach L0. The three arrows L0, R0 and R1 no longer form a circuit.

![We keep input A fixed and try two paths, each with its own set of dots. A dot means the row and column labels are neighbors on the path. The first path misses all four crossings of columns 0 and 1 with rows 0 and 2. Reordering the brown labels from 1,3,0,2 to 0,1,2,3 hits two of those cells.](walsh-circuit-covers-figures/04-paths.png)

**Why is row 0 labeled R0?** We label row 0 with R0 because each entry tells us how much of R0 we need to build the corresponding blue arrow.

In 2D, R0 = (1, 0) describes **one arrow along two axes**. It goes one step right and none up. Row 0 reads (+, +). It measures **one direction across two arrows**. The first + is L0’s step right. The second is L1’s.

In 4D we still label rows by direction. In path B, the top left dot links L0 and R0.

**Try the sum from page 3.** Both sides of **L0 + L1 = 2R0 + 2R2** reach (2, 0, 2, 0). To cancel rows 1 and 3, the blue coefficients must agree. That fixes both brown coefficients. Drop any arrow and only the all-zero relation remains.

Path A misses this circuit. Path B covers it and all 19 others. To refute the conjecture we must defeat **every** alternating path on the same two bases.

*Order four · 20 circuits checked directly · [Earlier graph counts][audit]*

## Why the two questions agree

The **four green cells** on page 3 reappear on page 5. In path B, the top left dot catches the change. Its edge, L0–R0, covers the circuit. Now fix any set of dots.

**In the table**, do the watched cells catch a change for every nonzero input?

**In the matroid**, do the edges for those same dots cover every circuit?

![The blue coefficients are 1,1,0,0 and the brown coefficients are 2,0,2,0. Keep only the nonzero terms, giving L0 plus L1 equals twice R0 plus twice R2. Subtract the brown side to get zero.](walsh-circuit-covers-figures/05-bridge.png)

Let H be the table and f the list of numbers we feed it. Each input number tells us how much of one blue column to take. The output Hf gives the amounts of the brown columns needed to reach exactly the same point.

**From circuits to cells.** Cross out all the columns with zero coefficients. If f is nonzero, what remains is a dependence. Keep discarding columns while the ones left are still dependent. When you stop, you have a circuit. An edge inside it gives a watched cell at a nonzero input and a nonzero output.

**From cells to circuits.** Start with a circuit. It has both colors because each basis is independent. Put the blue terms on one side of its equation and move the brown terms to the other. We have an input and its output. A watched cell at their crossing gives an edge in the circuit.

*In the paper · One list of observations, two bases*

## By adding and subtracting pairs of columns, we discover a necessary rule for placing dots.

Use **path B from page 5** for both (1, 1, 0, 0) and (1, −1, 0, 0). Its dots stay fixed. Only L0 and L1 have nonzero inputs, so we show just those columns. Read the outputs on the right. For each nonzero output, color that row’s brown label on the alternating path. The four colored labels in each picture form a circuit.

![Path B runs from L0 to R0 to L1 to R1 to L2 to R2 to L3 to R3. Adding L0 and L1 gives 2R0 plus 2R2. Both dots in row R0 fall on green, lighting the edges L0–R0 and R0–L1. Subtracting L1 from L0 gives 2R1 plus 2R3. Only the dot in row R1, column L1 falls on green, lighting the edge L1–R1.](walsh-circuit-covers-figures/06-two-signs.png)

**Follow one dot.** Find the dot in column L1, row R1. It means L1 and R1 are neighbors on the path. When we add, their cell stays white. When we subtract, the output in row R1 is 2. The cell turns green and the edge L1–R1 covers the circuit.

**The rule.** Look across the two columns together. To catch the sum, we need a dot in a row where the signs agree. To catch the difference, we need a dot where they differ. The same placement must work for every pair.

With just one nonzero input, only its column turns green, so every column needs a dot. Each label on a path has at most two neighbors. If no placement of **one or two dots per column** passes every pair test, no alternating path can cover every circuit.

*In the paper · What two columns force*

## Let’s build the larger example

With four arrows of each color, we found a path that works. What happens if we make the table bigger?

**Make four copies.** Arrange them in a square. Reverse every sign in the bottom right copy, shown in pink. Each new Walsh table is twice as wide and twice as tall.

![Start with the 2 × 2 sign table. Four copies with the bottom right signs reversed give the familiar 4 × 4 table. Repeat to get 8 × 8. Eight more doublings give 2,048 × 2,048. Keep the blue square in the upper left, rows and columns 0 through 1,608. The first two columns start with (+, +) and (+, −). Each column gives a blue arrow and each row names a brown coordinate direction.](walsh-circuit-covers-figures/06a-build.png)

**Make the cut.** Full Walsh tables come in powers of two. To get 1,609 columns we go up to 2,048, then keep the first 1,609 columns and the first 1,609 rows. Their labels run from **0 through 1,608**.

**That’s our matroid.** Take the 1,609 blue arrows and the 1,609 brown arrows. The matroid records which sets of these arrows are independent.

**First question.** The brown arrows form a basis. Do the shortened blue arrows still form a basis too?

**Second question.** Can any alternating path cover every circuit?

*In the paper · One list of observations, two bases · Choosing the columns*

## What can go wrong when we cut?

**Why keep 1,609?** With one or two dots per column, at most **1,608 columns** can pass every pair test, even with all 2,048 rows available (pages 18 and 19). So we take one more column. Removing rows gives us fewer places to put dots.

**Each row we drop removes one coordinate from every blue arrow.** Could two arrows become identical? Try three cuts of our 4 × 4 table.

**Read the labels in binary.** Each doubling adds a bit on the left. A 1 means the bottom half for a row or the right half for a column. Two new 1s put us in the bottom right copy, where the sign flips.

![Three cuts of our 4×4 table. We write 0, 1, 2, 3 in binary as 00, 01, 10, 11. A Walsh sign is minus if the row and column labels share a 1 in an odd number of positions, plus otherwise. In the two 2×2 cuts, labels 0 and 3 give identical arrows, while 0 and 1 give a basis. Keeping 0, 1 and 2 gives a basis too. Why isn’t 3×3 enough? The path L0 R0 L1 R1 L2 R2 covers all nine circuits.](walsh-circuit-covers-figures/07-cut.png)

**Compare the two 2 × 2 cuts.** With 0 and 3, both blue arrows are (1, 1). No alternating path can cover their circuit because two blue labels can’t be neighbors. But identical arrows can’t form a basis. The conjecture requires two bases.

Keeping 0 and 1 gives us (1, 1) and (1, −1), the two blue arrows from page 4. They already form a basis.

**A rule for any size.** Choose how many labels to keep. Start at 0 and skip none. Use the same list for rows and columns. For 1,609 labels, keep 0 through 1,608.

Turning a 1 into a 0 makes a binary label smaller, so it stays on our list. In pink, 3 (11) can become 1 (01) or 2 (10), but both are missing.

We’ve seen the rule work for two and three arrows. In the larger cut, **could one blue arrow be a combination of the others?**

*In the paper · Choosing the columns*

## Can we show that all 1,609 blue arrows are independent?

Suppose the pink cut on page 9 gives us the output **(1, 1)**. Did we take one step along L0 or one along L3? The output alone can’t tell us.

If one blue arrow is a combination of the others, two inputs give the same output. So **if we can always recover the input, the arrows are independent.**

On page 7 we combined two blue columns to see which brown outputs survived. **Now work backward.** Which blue amounts survive when we combine two brown outputs?

**Try the 3 × 3 cut.** Take four steps along L0, one along L1 and two along L2. In the calculations below, L labels stand for input amounts and R labels for outputs.

![The three blue amounts 4, 1 and 2 give the brown outputs 7, 5 and 3. Subtract the second output from the first and halve the difference to recover 1 for L1. The first and third give 2 for L2 the same way. Add the last two outputs and halve the sum to recover 4 for L0.](walsh-circuit-covers-figures/07a-working-backward.png)

**Subtract.** In R0 − R1, matching signs cancel. Only L1 survives, doubled. Halve the difference to get **1**. R0 − R2 gives twice L2, so L2 is **2**.

**Add.** R1 and R2 have opposite signs at L1 and L2. Those amounts cancel, leaving two copies of L0. Halve the sum to get **4**.

**A second way to get L0.** Subtract L1 and L2 from R0 to get 7 − 1 − 2 = **4**. Why does this match the average? R0 is the total. R1 subtracts two copies of L1 from it. R2 subtracts two copies of L2. Averaging subtracts one of each.

We can recover any input, so **the three arrows are independent.** R0 has only plus signs at every size. Even with 1,609 arrows, subtracting the other 1,608 amounts from the total gives us L0.

*In the paper · Choosing the columns*

## What if two signs change together?

Go back to the full 4 × 4 table. Each blue arrow gains a fourth coordinate. Keep the first three amounts and add three steps along L3. The output is **(10, 2, 0, 4)**.

**Repeat the three calculations.** Does L3 cancel in any of them?

![The full table gives outputs 10, 2, 0 and 4. Half the difference between R0 and R1 now gives L1 plus L3, or 4. Half the difference between R0 and R2 gives L2 plus L3, or 5. The average of R1 and R2 gives L0 minus L3, or 1.](walsh-circuit-covers-figures/07b-overlap.png)

**L3 survives all three. Why the minus in L0 − L3?** L3’s label is 11. R1 (01) and R2 (10) each share one 1 with it. By the Walsh rule, both subtract L3. Their average keeps that minus. Subtracting either output from R0 turns it into a plus.

Using the total still gives the same answer, 10 − 4 − 5 = **1**. Both subtotals include L3, so we took it away twice.

**Can the subtotals give us R3?** We need minus signs on L1 and L2. To turn a plus into a minus, subtract twice the amount. Using both groups gives 10 − 8 − 10 = **−8**. But R3 gives **4**. Why?

We counted L3 once, then subtracted it twice in each group. That leaves −3 copies. R3 needs +1. The gap of 12 is **four copies of L3**, so L3 is **3**. Subtract 3 from the two subtotals to get **1** for L1 and **2** for L2. The total leaves **4** for L0.

*In the paper · Choosing the columns*

## Can the labels tell us how to work backward?

We can find those four copies of **L3** directly. Start with its label, **11**. Each 1 can stay on or turn off. That gives four row labels, 00, 01, 10 and 11.

**Use the signs in L3 itself.** Each chosen row shares all its 1s with L3. Add outputs whose row labels have an even number of 1s and subtract those with an odd number. We get **R0 − R1 − R2 + R3**. Below, we’ve flipped every sign in rows 1 and 2.

![After reversing rows 1 and 2, columns 3 and 7 each contain four plus signs. The other columns cancel. Dividing by four gives L3 with four columns and L3 plus L7 with eight. The last of 1,609 columns has label 11001001000. Each of its four 1s can stay on or turn off, giving 16 row labels.](walsh-circuit-covers-figures/07bb-labels.png)

**With four columns**, only L3 survives. Divide by four to get (10 − 2 − 0 + 4) ÷ 4 = **3**. **With eight**, we write 3 as 011. Both 011 and 111 end in 11, so we get **L3 + L7**. If we knew L7 first, we could subtract it.

**Which columns survive?** Any column with 1s in all the chosen positions matches every sign we used. Each row contributes one copy, so divide by the number of rows. If a 1 is missing, pair rows that differ only at that bit. The column has the same sign in both. We add one row and subtract the other, so they cancel.

**Start at the last column.** The four 1s in the label for 1,608 give us 16 rows. Only L1608 has all four 1s. Any extra 1 would make the label too large. Combine the outputs as shown and divide by 16 to get **L1608**.

**Work backward.** The surviving columns form a group. The label we chose is the smallest in that group. We already know the other amounts, so we can subtract them.

*In the paper · Choosing the columns*

## How can we keep track of all the groups?

We now have one group per label. The paper records them in a table called **Z**. Here it is for four arrows. Each blue arrow gets a row and each group gets a column. Write **1** if the arrow belongs and **0** otherwise.

**Read down.** Group 00 includes everyone. Group 01 takes labels ending in 1, group 10 takes those starting in 1, and group 11 takes the overlap.

Keep the total, subtract twice each subtotal and add back four times the overlap. That’s where the multipliers **1, −2, −2 and 4** come from.

![The membership table Z has rows 1000, 1100, 1010 and 1111. Reading down gives the four sums 10, 4, 5 and 3. Scaling by 1, −2, −2 and 4 gives 10, −8, −10 and 12. Reading across selects which of these numbers to add for each output. The four outputs are 10, 2, 0 and 4.](walsh-circuit-covers-figures/07c-groups.png)

**Read across.** Use row 0 for R0, row 1 for R1 and so on. Each 1 tells us to add the scaled number below it. R1 uses the first two, giving 10 − 8 = **2**. R3 uses all four, giving 10 − 8 − 10 + 12 = **4**.

**Read backward.** Hide the blue amounts. The calculations on pages 11 and 12 gave us the four sums **10, 4, 5, 3**. Start in the last column of Z. Only L3 belongs to group 11, so its amount is **3**. Move left. Each time, subtract the amounts we already know. That gives us **2** for L2, **1** for L1 and **4** for L0.

*In the paper · Choosing the columns*

## Do the groups always match the Walsh table?

On page 11 we used the Walsh table to turn the blue inputs **(4, 1, 2, 3)** into the brown outputs **(10, 2, 0, 4)**. On page 13 we grouped the inputs using Z and got the same outputs. Will the two methods agree for every input, even with 1,609 arrows?

Return to the eight columns on page 12. Take one step along L7 and leave the other inputs at zero. **What does that step contribute to R3?**

![For one step along L7, the group sums and the signs in the original Walsh table agree at every row shown. Both give +1 at R0, −1 at R1, +1 at R3 and −1 at R7. In row R3, groups 000, 001, 010 and 011 contribute 1, −2, −2 and 4. Each new shared 1 adds a copy of the previous terms multiplied by −2.](walsh-circuit-covers-figures/07d-shared-bits.png)

**Read the Walsh table.** L7 (111) and R3 (011) share two 1s. Even means **+1**.

**Use the groups.** A group counts if each of its 1s appears in the same position in both 111 and 011. That leaves 000, 001, 010 and 011. Each 1 in a group label gives a factor of −2. We get 1 − 2 − 2 + 4 = **+1**.

**Why must they agree?** Each row shown shares one more 1 with L7. From R1 to R3, we keep groups 000 and 001. Turning on the new bit gives two more groups, 010 and 011. Each new term is the old one times −2.

With no shared 1s, only the total counts. We start at **+1**. Each new shared 1 adds −2 times the previous sum, flipping its sign. An even number of flips gives **+1** and an odd number gives **−1**. We kept every smaller label, so every group we need is there.

The methods agree for each arrow and therefore for any input. Page 12 showed how to recover that input. **All 1,609 blue arrows are independent.**

**That answers our first question.** Each color forms a basis. We can put Z away and turn to the second question. Can any alternating path cover every circuit?

*In the paper · Choosing the columns*

## Back to the dots on the sign table

Suppose an alternating path covers every circuit. Mark its edges on **the sign table from page 8**. The signs stay fixed. The dots depend on the path.

Pick two columns **x and z**, say **L0 and L1**. A dot where their signs match catches the sum. A dot where they differ catches the difference. We need both (page 7).

![The same blue square as on page 8. A possible path starts L0, R0, L1, R1. A dot in L0 picks row 0, where the signs in L0 and L1 agree. The two dots in L1 pick rows 0 and 1, giving an agreement and a disagreement. Each comparison gives one bit. For any columns x and z, using only the dots in x, B is 1 for all agreements, C is 1 for all disagreements and E is 1 when the comparisons all give the same answer.](walsh-circuit-covers-figures/08-votes.png)

**One dot, two signs, one bit.** A dot in x picks one row. Compare x and z there. A match gives **0**. Either kind of difference, (+, −) or (−, +), gives **1**.

**B** asks “Do the signs agree in every row watched by x?” **C** asks “Do they differ in every one?” Record yes as 1 and no as 0 in row x, column z of each table. Swap x and z to check the dots in z.

**E asks whether the comparisons all gave the same answer.** With one dot, yes. With two, **1, 1** means the signs differed both times, so E is 1. A match and a difference give E = 0. That pair already passes.

*In the paper · The binary matrices B, C and E*

## A table with ones on the diagonal

The four-column path on page 7 starts just like the one on page 15. L0 watches row 0 and sees agreement. L1 watches rows 0 and 1 and sees one of each. So B has a 1 at (0, 1) and a 0 at (1, 0).

![Multiplying corresponding entries of B and its transpose gives the identity table. Repeating with C gives zero. With E equal to B plus C, the two cross terms in the expanded sum cancel in pairs.](walsh-circuit-covers-figures/09-identity.png)

**Flip B across the diagonal and multiply matching cells.** For different columns x and z, this pairs **(x, z) with (z, x)**. If both entries in B were 1, every dot in either column would see a match. We’d miss the difference. If both entries in C were 1, we’d miss the sum.

Each column agrees with itself. So only the diagonal survives for B, and nothing survives for C.

**E = B + C.** The signs can’t always agree and always differ at once. A yes in either table gives a yes in E. For these tables we add bits modulo two, so **1 + 1 = 0**. Our arrows are still real.

Expand the products in the last line. The same extra term appears twice, so it vanishes. Now we can take advantage of E’s simpler rows.

*In the paper · Identity (2). Every product on this page is entry by entry.*

## How to build a row

Try a fresh example. At column 0, watch rows 1 and 2. Compare column 0 with each of the four columns in turn. For each comparison, write 0 if the signs agree and 1 if they differ.

![Across columns 0 to 3, the two comparison rows are 0101 and 0011. Their product gives 0001. The rows of B and C are 1000 and 0001. Their sum E is 1001 and equals the all-ones row plus the two comparison rows modulo two.](walsh-circuit-covers-figures/10-bits.png)

Row 1 checks the last bit of the column label. Row 2 checks the next bit. To spot **two differences**, multiply the matching bits. Only column 3 gives a 1. To spot **two agreements**, first swap zeros and ones in each row, then multiply. Only column 0 gives a 1.

Add the two answers. We get **1001**. Try making that same row by adding 1111, 0101 and 0011, one position at a time.

**Why does that work?** Call the two bits t and u. In **E = (1 + t)(1 + u) + tu**, the two copies of tu cancel. That leaves **1 + t + u**. We can build E from just the constant row and the single bits.

*Try it · With three ones in a position, two cancel and one remains.*

## Can we find a small rank?

The identity table needs 1,609 independent rows. If the two products on page 16 together supply fewer, **no alternating path can cover every circuit**. A table’s **rank** is the largest number of independent rows we can pick. To bound it, count the building blocks we can add to make every row.

![One constant, eleven individual bits and 55 distinct pairs of bits give at most 67 independent rows for B and C. For E the pair terms cancel, leaving at most 12. Each product needs at most 12 times 67 rows.](walsh-circuit-covers-figures/11-rank.png)

The labels 0 through 1,608 fit in 11 bits. For a row of B or C, fix x and vary z. Each comparison adds selected bits of z and the matching bits of x, modulo two. Multiplying two comparisons gives products of bits. A bit squared is itself, leaving 11 × 10 ÷ 2 = 55 distinct pairs. In E they cancel.

Flipping across the diagonal preserves rank. Each product in the identity pairs a table of rank at most 12 with one of rank at most 67. Multiplication distributes over addition, so 12 × 67 = 804 products of building blocks suffice. Together the two lists give **at most 1,608**.

*In the paper · The rank bound*

## Why 2,048? Why 1,609?

On page 8 we doubled the Walsh table until it had 2,048 columns. Could we have stopped at 1,024? Each column needs one independent row in the identity table. Let’s repeat the count on page 18 for different numbers of bits.

![Compare each full Walsh table with the rank bound using all its label bits. At 8 bits there are 256 columns against a limit of 666. At 9 bits the counts are 512 and 920. At 10 bits they are 1,024 and 1,232. At 11 bits the columns first outnumber the limit, 2,048 against 1,608. At 12 bits the counts are 4,096 and 2,054. The first cut above the eleven-bit limit keeps 1,609 columns.](walsh-circuit-covers-figures/11a-first-limit.png)

**Try 10 bits.** Even if we keep all 1,024 columns, the limit of 1,232 leaves room for every row we need. This count can’t rule out a path.

**Add one bit.** The table doubles. E goes from 11 building blocks to 12. B and C each gain the new bit and its ten pairs with the old bits, going from 56 to 67. For the first time, **we need more rows than the two products can supply.**

**Does the cut have to be odd?** No. At 1,608 the counts could tie. Keeping the first 1,609 rows and columns puts us one over the limit. The first 1,610 work too.

*For 1 through 7 bits, the limits are 8, 24, 56, 110, 192, 308 and 464. All exceed the table size.*

## One row too many

Each row of the identity table has a 1 where all the others have a 0. No row can be made by adding the others. We need 1,609 independent rows. With at most two dots per column we can supply only 1,608. So to cover every circuit, **at least one blue label needs three or more brown neighbors.**

![Two blocks representing the 804 rows allowed by each rank term fall short of 1,609 by one. Higher row labels such as 2048 are still available as neighbors but cannot affect the comparison with the first 1,609 columns through their higher bits.](walsh-circuit-covers-figures/12-one-more.png)

At every larger rank we still test the first 1,609 columns with all their neighbors. Even row 2,048, available from rank 2,049, adds no new bits to the test. We don’t know the smallest example.

**One alternating path · Conjecture 2 (P⁺).** Can one line cover every circuit? No. A blue label has room for one neighbor on the left and one on the right.

**Alternating cycles · Property (R⁺).** Could we do better with one or more circles, still alternating blue and brown? Closing a line into a circle gives the ends a second neighbor. But the circles can’t share labels, so no label gets a third. This weaker property fails too.

**Back to signing.** Knowing the inputs, we can decide where to look next. Can we always choose the signs deterministically in nearly linear time? That remains open.

*Read on · [Conjecture 2][bs] · [The cycle property][cycles] · [Earlier proof at rank 2,048][alternating] · [The signing question][hs]*

---

[Paper](walsh-circuit-covers.pdf) · [TeX](walsh-circuit-covers.tex) · [Printable guide](walsh-circuit-covers-guide.pdf) · [Lean proof and verification](../lean/WalshCover/README.md) · [Small examples](../artifacts/walsh-cover/check_examples.py)

[graph]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/records/58570a4a-8107-45cc-9a3a-ea92aa8c290a.md
[result]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/records/012b16d3-27d0-4ca4-9e67-884412b8677e.md
[audit]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/records/3005c8d7-1bdf-4b14-b171-5e7fa073e0a2.md
[pause]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/records/dd22a8bb-48b4-4b8c-990b-727e4fd81292.md
[commit]: https://github.com/robbiemu/sufficient-work/commit/985a3f6e10c536024d4550189197dc79f29ee925
[hs]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md
[observation]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/artifacts/hs-heavy/uncertainty.md
[alternating]: https://github.com/robbiemu/sufficient-work/blob/985a3f6e10c536024d4550189197dc79f29ee925/artifacts/hs-heavy/alternating.md
[bs]: https://arxiv.org/pdf/2302.01445#page=12
[cycles]: https://arxiv.org/pdf/2302.01445#page=11
[problem]: https://berkri.web.elte.hu/memmorg/index.php/open-problems/covering-the-circuits-of-block-matroids-by-paths/
