# Which page would you read next?

*An illustrated guide to [When Feedback Saves Reads in RefineKV](refinekv-mixed-state-rescoring.pdf) · [TeX source](refinekv-mixed-state-rescoring.tex) · [Executable example][quartet]*

Follow a held-out decoder example from attention repairs through cache growth.
[Illustrated engineering companion](rekv-certified-compact-attention-guide.md)

Take 32 numbers. Their smallest is −8, their largest is +8 and their average is zero. How many times does +8 appear?

It could appear once. It could appear sixteen times. We'll work out what that difference does to a language model's calculation, then follow it all the way to a bill for reading data from memory.

[RefineKV §7][question] asks whether, after reading some pages in full, it's worth scoring the remaining pages again. We'll follow one query through **cache 2**, one of four equally likely inputs. Keep a pencil handy for the five predictions. The [worked answers](#worked-answers) are at the end.

## 1. Read one page two ways

When a language model computes **attention**, it takes a weighted average of information from earlier positions. It has stored a **key** and a **value** at each position. The key helps determine the weight. The value is what goes into the average. This collection of pairs is the **key–value cache**, or **KV cache**. Call one pair a *row* and 32 consecutive rows a *page*.

A **query** is a list of numbers used to compare the current position with each key. A **head** does this calculation with its own query and gets its own answer. In our example six heads use the very same stored keys and values. That's a **shared cache**. Reading one page supplies all six heads.

Each key and each value is a list of 128 numbers, called *coordinates*, numbered from 0 to 127. Start with head 2. Its query looks at just one number in a key, coordinate 2. Call that number $k$. The weight of the row is

$$
e^{x}, \qquad x=\frac{251}{32}\frac{k}{\sqrt{128}}.
$$

The $251/32$ comes from this head's query. Dividing by $\sqrt{128}$ is a scaling convention for keys with 128 coordinates. The exponential $e^x$ turns the comparison into a positive weight. You can use the three weights below without calculating an exponential yourself. We'll round the displayed answers.

| Key coordinate $k$ | Weight |
|---:|---:|
| +8 | about 256.30517259 |
| −8 | about 0.00390160 |
| 0 | exactly 1 |

The weight at −8 is the reciprocal of the weight at +8. The two keys add to zero. **Their weights add to about 256.31.** Two zero keys would contribute just 2.

![Two strips of 16 pairs. The first has one pair of extreme keys and 15 zero pairs, with mass 286.31. The second has 16 extreme pairs, with mass 4,100.95. Both have minimum −8, mean zero and maximum +8.](refinekv-mixed-state-rescoring-figures/01-key-pairs.svg)

*Figure 1. Each tile stands for two rows. The summary records the range and mean of this coordinate. It loses the number of filled tiles.*

### Add the weights, then work out the answer

Call the sum of the weights the **mass**. Let $p$ be the weight at +8. We can now calculate both page masses.

- **One extreme pair.** The two extreme rows contribute $p+1/p$. The other 30 each contribute 1. The mass is $p+1/p+30\approx286.31$.
- **Sixteen extreme pairs.** Each pair contributes $p+1/p$. The mass is $16(p+1/p)\approx4{,}100.95$.

The values alternate +1, −1 in both versions. More precisely, these are their first coordinates. The other 127 are zero, so we can do all the arithmetic with one number. The positive key in an extreme pair comes with value +1, the negative key with −1. The pair contributes $p-1/p$ to the weighted sum of values. On a pair of zero keys the contribution is $1-1=0$.

If this page were the entire cache, we could divide by its mass to get the exact attention answer.

| Page | Weighted average | Approximate answer |
|---|---|---:|
| One extreme pair | $(p-1/p)/(p+1/p+30)$ | 0.89519 |
| Sixteen extreme pairs | $(p-1/p)/(p+1/p)$ | 0.99997 |

In the second row a factor of 16 cancels. The answers are fairly close to each other. The masses differ by a factor of more than 14. When we add other pages, their values will have to share the total weight with this page. That is where the difference in mass will matter.

An **exact read** opens a page and uses all 32 original keys and values. To avoid that read, a reader can use a **representative**. It counts the page's mean key and mean value 32 times. Both means here are zero. The representative gives mass $32e^0=32$ and weighted sum zero in both versions.

The reader also knows the minimum and maximum key in each coordinate. Together those ranges form a **box** around the keys. Even with the box, the reader can't tell the two arrangements apart.

> **Predict 1.** Replace one zero pair in the first strip by a second extreme pair. What happens to the summary? How much mass does head 2 gain?

## 2. Put that page into four different caches

Every cache has the same layout. First comes a block called **A**, with 256 pages. Next come **B0, B1, B2 and B3**, with 64 pages each. At the end is one more row, the **exact suffix**, already available to the reader. Its key and value are zero. It contributes mass 1 and weighted sum zero.

The only question about the identity of the cache is *which coordinate of A has just one extreme pair?* In cache 0 it's coordinate 0, in cache 1 it's coordinate 1, and so on. The pattern repeats on every page of A. Of coordinates 0 through 3, the other three each have sixteen extreme pairs. All pairs follow the sign pattern in Figure 1, starting positive. The single extreme pair always occupies the first two rows.

![A has 256 pages, followed by four groups of 64 pages and one exact row. Opening one page of A in cache 2 reveals 16, 16, 1 and 16 extreme pairs on coordinates 0, 1, 2 and 3.](refinekv-mixed-state-rescoring-figures/02-reveal.svg)

*Figure 2. The top is the layout the reader knows. The bottom is what it learns from opening a page of A. Each little square still stands for a pair of rows.*

The B pages are identical across the four caches. On every page of B2, coordinate 2 alternates +4.5, −4.5 sixteen times. All its other key coordinates are zero. The same recipe on coordinates 0, 1 and 3 gives B0, B1 and B3. Throughout A and the B groups, the values alternate +1, −1 as before. All unused coordinates are zero.

Here are the six queries. Each uses one coordinate and multiplies it by the number in the middle column before dividing by $\sqrt{128}$.

| Head | Query multiplier | Key coordinate used |
|---:|---:|---:|
| 0 | 249/32 | 0 |
| 1 | 250/32 | 1 |
| 2 | 251/32 | 2 |
| 3 | 252/32 | 3 |
| 4 | 253/32 | 0 |
| 5 | 254/32 | 1 |

Every entry in the keys, values and queries fits exactly in **BF16**, a two-byte number format. The page summaries, including all the boxes and value bounds, are identical across the four caches. So are the queries, page numbers and suffix. We allow the reader to know the entire recipe and all four possibilities. It receives no extra clue about which cache it has.

In cache 2, opening one A page shows that head 2 gets the small mass gain. We'll call it a **light head**. The others are **heavy heads**. Notice that you can identify the cache after one read. We'll see why the reader still has to pay for the other 255 pages of A.

> **Predict 2.** Suppose coordinate 1 has the single extreme pair instead. Which heads are light? Which B group can help both of them with a single read?

## 3. Calculate head 2's full answer in cache 2

Let's give ourselves a view of all the keys for a moment. We want to know the answer the reader is trying to approximate.

With all pages represented by their means, the mass starts at

$$
Z_0=512\times32+1=16{,}385.
$$

The weighted sum is zero. Now replace the representatives of A by their rows. Each page gains $p+1/p-2\approx254.30907$ in mass. The new total is

$$
L=16{,}385+256(p+1/p-2).
$$

This gives $L\approx81{,}488.12$ for the light head. The weighted sum is now $256(p-1/p)\approx65{,}613.13$. With just A open, head 2's answer is therefore about **0.80519**.

What remains? Head 2 sees only zero keys in B0, B1 and B3. Their exact contributions already agree with their representatives. In B2 the weight at +4.5 is $s\approx22.64258575$, and the weight at −4.5 is $1/s\approx0.04416457$. Each B2 page has sixteen such pairs. Opening one adds

$$
n=16(s+1/s-2)\approx330.988
$$

to the mass. It adds $16(s-1/s)$ to the weighted sum. Open all 64 B2 pages and you can now calculate the full answer.

| Head 2 in cache 2 | Weighted sum | Mass |
|---|---:|---:|
| After A opens | 65,613.125 | 81,488.123 |
| Gain from B2 | 23,140.783 | 21,183.232 |
| Full calculation | 88,753.909 | 102,671.355 |

Divide the full weighted sum by the full mass. (We rounded each table entry separately.) The answer is about **0.86445**. After just A, the actual error was about $0.86445-0.80519=0.05926$.

We want an error of at most **0.05 times the largest length of any original value vector**, on every head. That length is 1 here, so the limit is 0.05. After A, head 2 really is outside the limit. How can a reader decide when it's safe to stop without first doing the full calculation we just did?

## 4. Give the reader a way to stop

An **acceptance bound**, or **certificate**, is a number the reader can calculate that is guaranteed to be at least as large as the error. When the bound is at most 0.05 on each head, both readers in our comparison may stop. A large bound can also occur when the actual error is small.

We use [RefineKV's original Eq. 4][eq4]. The published reader uses a threshold on each page's score to decide what to open in one pass. Here we use the same scores to order the pages, and their sum to decide when the answer is safe. Let's build that sum.

### Two things a representative can get wrong

First, it can give a page too little mass. For head 2, every A page might contain sixteen extreme pairs. The box allows that even in cache 2. The mean also has to be zero. The mass is largest when half the keys sit at each extreme. To see why, draw the exponential curve between the two extremes. It lies below the straight line joining its endpoints. The average height of the line is its height at the mean, halfway between the endpoint heights. Using sixteen copies of each endpoint reaches that upper bound. Subtract the starting mass of 32 to get

$$
m=16(p+1/p-2)\approx4{,}068.945.
$$

Call this allowance the **margin**. The actual gain on our light head is $m/16$. A heavy head gains its entire margin, calculated with its own query multiplier. On B2 the margin is $n\approx330.988$, and head 2 gains all of it.

Second, a page's mean value can differ from its weighted average. We saw zero turn into about 0.89519 on the first page. RefineKV assigns a coefficient to cover this difference. For our B2 page it is

$$
b=32\frac{s-1}{s+1}\approx29.293.
$$

For A, use $p$ in place of $s$. The coefficient is about 31.751. On a page where the head sees only zero keys, the margin and this second coefficient both vanish.

Keep three totals for one head.

| Total | What to add up |
|---|---|
| $Z$ | Mass in the current calculation, using exact rows where open and representatives elsewhere |
| $M$ | Margins on the closed pages |
| $D$ | Coefficients for the mean-value error on the closed pages |

In units of the largest original value length, the certificate is

$$
E=2\left(\frac{M}{Z+M}+\frac{D}{Z}\right).
$$

### Where the two fractions come from

Imagine correcting the answer in two steps. First give each closed page its true weighted average but leave its mass at 32. In our example the change in the average of a B2 page is at most $2b/32$. Its share of the total mass is $32/Z$. Multiply those numbers and the page can change the answer by at most $2b/Z$. Add the allowances from all closed pages to get $2D/Z$.

You can check the page allowance yourself. Sixteen pairs give a weighted average $(s-1/s)/(s+1/s)$, as in Figure 1. That is at most $2(s-1)/(s+1)$. Cancel the common factor $s-1$ and the inequality reduces to $(s+1)^2\le 2(s^2+1)$. Subtract the left side and you're left with $(s-1)^2\ge0$. The same argument works on A. Zero pairs only add mass to the denominator.

Now add the missing mass. Suppose the closed pages actually gain $G$ altogether. The new weight has share $G/(Z+G)$ of the full calculation. The average carried by the extra mass and the average before we add it both lie between −1 and +1. They can differ by at most 2. The change is at most $2G/(Z+G)$. The reader doesn't know $G$, but $G\le M$. Using $M$ gives the other term, $2M/(Z+M)$.

This explains the certificate for our values. Section 3 of the [manuscript](refinekv-mixed-state-rescoring.pdf) proves the bound for vectors and general pages.

### Score each page

A closed page contributes one piece of each fraction. For a B2 page on head 2, its **score** is

$$
r=\frac{n}{Z+M}+\frac{b}{Z}.
$$

Twice the sum of the scores on a head gives its certificate. To choose a page for the whole cache, take that page's **largest score across the six heads**. Any one head can make a page worth opening. To stop, check the **sum on each head**. All six must pass.

Before any reads, both coefficients on A exceed the corresponding ones on a B page, on every head. The denominators are the same for every page scored by a given head. So A comes first. Our reader follows this first ranking through all 256 A pages.

## 5. Watch the scores change

Let's calculate the starting score of a B2 page on head 2. The mass is $Z_0=16{,}385$. The 256 A pages each carry margin $m$, and the 64 B2 pages each carry margin $n$. So the larger denominator is

$$
Z_0+256m+64n\approx1{,}079{,}218.20.
$$

Divide $n$ by that number and $b$ by 16,385. Add the results. The starting score is about **0.002094**.

After A opens in cache 2, $Z=L\approx81{,}488.12$ for head 2. Only the 64 B2 pages have positive margin. So $M=64n$ and $Z+M$ is about 102,671.36. The new score of each B2 page is

$$
\frac{330.988}{102{,}671.36}
+\frac{29.293}{81{,}488.12}
\approx0.003583.
$$

For comparison, keep **the very same head 2** and put it in cache 0. Now it sees sixteen extreme pairs on each A page. Its mass after A would be

$$
U=16{,}385+256m\approx1{,}058{,}034.97.
$$

The B2 pages haven't changed at all. Yet their score on head 2 would now be $n/(U+64n)+b/U\approx0.000334$. Both denominators are much larger. Each B2 page has much less influence on the answer.

Back in cache 2, heads 0, 1, 3, 4 and 5 all get the large gain. Here is what happens when we update the six scores per page and take the largest again.

![Before A opens, the shared scores of B0 through B3 are all about 0.0021 per page. In cache 2 the refreshed scores are 0.000341, 0.000337, 0.003583 and 0.000331, respectively. B2 now ranks first.](refinekv-mixed-state-rescoring-figures/03-risk.svg)

*Figure 3. The dashed line approximates the four nearly equal starting scores. The bars show the scores after A opens. Multiply the scores by 1,000 to read the chart.*

Why did B2's score actually **rise**? Before reading A, the reader had to allow sixteen extreme pairs on each A page, even on head 2. Opening A removes that large allowance from $M$ and adds only one pair's gain per page to $Z$. So $Z+M$ falls from about 1,079,218 to 102,671. The first fraction grows by more than the second one shrinks. On the heavy heads the gain equals the allowance, so $Z+M$ stays put while $Z$ grows. **The head that gained the least mass now gives its own B group the highest score.**

Only two rankings are needed. The first puts A first. The second, a **refresh**, puts B2 first among the remaining pages. The same calculation points to B0 in cache 0, B1 in cache 1 and B3 in cache 3.

## 6. Find the first passing page

### Why can't we leave even one A page closed?

The rules matter here. A page counts as open only after an actual read of all its keys and values. Even if we know what an unread page contains, its representative and the original box allowance stay in the calculation. Both readers use this rule. Neither gets a partial read, a different summary or permission to replace the certificate with a guess about the answer.

For the certificate to pass, its first term alone must be small enough.

$$
\frac{2M}{Z+M}\le0.05.
$$

Multiply by 20 and then by $Z+M$. This gives $40M\le Z+M$, or **$39M\le Z$**.

On head 2 in cache 2, one closed A page means $M\ge m$, with $m\approx4{,}068.945$. Then $39M$ is at least about 158,689. But even the full mass is only about 102,671. Opening pages adds mass, so $Z$ can never exceed that full amount. One closed A page makes the inequality impossible.

### How many pages of B2 can stay closed?

Suppose $k$ of them stay closed after A opens. Every closed B2 page withholds exactly $n$ mass. Write $Z^*$ for the full mass, about 102,671.36. Then

$$
M=kn,\qquad Z=Z^*-kn,\qquad D=kb.
$$

Put the first two into $39M\le Z$.

$$
39kn\le Z^*-kn \implies 40kn\le Z^*.
$$

Divide the full mass by $40n$. This gives $k\le Z^*/(40n)\approx7.75$. Pages come whole. We can leave **at most seven** closed. We need at least $64-7=57$ open.

So far we've used only one of the two terms. Could the second term force us to read more?

> **Predict 3.** With 56 B2 pages open, head 2's mixed calculation gives about 0.85841. With 57 open, it gives about 0.85918. Compare both to the full answer, 0.86445. Which answer is close enough in fact? Which can the reader certify?

Use the whole formula. Since $Z+M=Z^*$, it simplifies to

$$
E=2k\left(\frac{n}{Z^*}+\frac{b}{Z^*-kn}\right).
$$

At 57 open, $k=7$. Subtract seven times 330.988 from 102,671.36 to get about 100,354.44 in the second denominator. Substitution gives

$$
E\approx14\left(\frac{330.988}{102{,}671.36}
+\frac{29.293}{100{,}354.44}\right).
$$

That's about **0.04922**. Head 2 passes.

![Four rows of 16 B2 pages. After 56 openings the head 2 bound is 0.05627 and fails. Opening the marked 57th page brings it down to 0.04922 and passes. Seven closed pages remain.](refinekv-mixed-state-rescoring-figures/04-threshold.svg)

*Figure 4. Read the squares left to right. The dot marks the first passing page. If the reader can check only at the end of a row, it must finish all four rows.*

### Check the other five heads and the other caches

The largest heavy-head score in Figure 3 is about 0.000341. Each heavy head has only 64 pages with nonzero score after A. Even with all 64 closed, its certificate is below $2\times64\times0.000341\approx0.04365$. So the other five heads already pass.

For the other caches we can repeat the calculation with the six query multipliers. Here is a short way to check all of them. Use $m,n,b,L,U$ as above, recalculated for whichever head we are checking. The [rational bounds in Appendix A](refinekv-mixed-state-rescoring.pdf) give

$$
m>10n,\qquad 243n<L<251n,
$$

$$
U>3{,}000n,\qquad b<0.092n.
$$

These four comparisons are enough.

1. **Every A page is required.** On any light head, full mass is $L+64n<315n$. A closed A page would give $39M>390n$.
2. **Eight closed pages in the light group are too many.** They would require full mass of at least $40\times8n=320n$.
3. **Seven closed pages work.** The two denominators exceed $(243+64)n$ and $(243+57)n$. Cancel $n$ in each fraction. The bound is below $14(1/307+0.092/300)<0.05$.
4. **Heavy heads pass after A.** Their bound is below $128(1/3064+0.092/3000)<0.05$, even with their own group closed.

The light score after A exceeds $1/315$, while the heavy score is below $1/3064+0.092/3000$. This also verifies the ranking in all four caches. Opening more pages can only lower the certificate because $M$ and $D$ shrink while $Z$ grows.

**We now know exactly which sets pass.** They contain every page of A and at least 57 pages of the B group indicated by the cache number. Other pages are optional.

## 7. Try to do as well with one order

Suppose you have to write down a list of all 512 page numbers before opening the first prompt page. You can put them in any order you like. Since all four inputs look identical to you, the same list must work for all four.

You still get **adaptive stopping**. As you read down the list, you can use everything you've learned to decide whether to stop. But if you continue, you must read the next page on the list. You can't skip ahead. The part of a list up through a given place is called a **prefix**.

Here's a good order. Open A. Then open 57 pages from each of B0, B1, B2 and B3 in turn. Put the remaining seven from each group at the very end.

![Four nested prefixes of a single order. Each contains the 256 pages of A. Successive prefixes add 57 pages from B0, then B1, then B2, then B3. Each is the earliest stop for one cache.](refinekv-mixed-state-rescoring-figures/05-prefixes.svg)

*Figure 5. The numbers in the four columns are pages already open in each B group. Read down the rows. Earlier reads stay in the count, even when they were useful in a different cache.*

> **Predict 4.** Fill in the four stopping counts in Figure 5. Could an order that interleaves B0 through B3 let *three* caches stop by 400 pages? Try to count the pages those three stops would have in common.

### Why this order is optimal

Imagine any list, even one that mixes A and B pages from the beginning. Put a mark where each of the four caches first passes. Read the marks in order.

- At the first mark, the prefix must contain all 256 pages of A and at least 57 pages of one B group. That's at least **313**.
- At the second mark, the prefix still contains every page up to the first mark. It must *also* include 57 pages of a different B group. That's at least **370**.
- At the third mark, three different B groups must have supplied 57 pages each. That's at least **427**.
- At the fourth mark, all four groups must have supplied 57 each. That's at least **484**.

Count A just once. The four B groups have no pages in common. That gives the lower bound $256+57j$ for mark number $j$, even if several marks fall in the same place. The order in Figure 5 attains all four bounds. Its mean is

$$
\frac{313+370+427+484}{4}=398.5.
$$

No one reads half a page. This is an average over the four equally likely caches. Drawing a random list in advance doesn't lower it. For every draw independent of the cache identity, the same argument applies to the four possible stops. We're requiring success in every cache.

### Move the marks to the allowed checkpoints

The replay checks at the start and after each of 32 batches. With 512 pages, each batch is 16 pages. The **grid** of possible stopping counts is 0, 16, 32, …, 512. A batch can contain any 16 pages. This grid spaces the checks equally in *page count*.

Move each mark forward to the next multiple of 16. For instance, 427 falls between 416 and 432, so cache 2 must read five more pages. Round each count before taking the mean.

| Cache | Best common order, every page | Same order, grid | One refresh, grid |
|---:|---:|---:|---:|
| 0 | 313 | 320 | 320 |
| 1 | 370 | 384 | 320 |
| 2 | 427 | 432 | 320 |
| 3 | 484 | 496 | 320 |
| **Mean** | **398.5** | **408** | **320** |

The grid mean for the common order is $(320+384+432+496)/4=408$. The refreshed reader can take A and go straight to the indicated group. It needs 313 pages in each cache, so on the grid it reads 320. It's impossible for *any* policy to pass sooner on this grid.

![Grid stops for cache 2. Both orders read all 256 A pages. The refreshed reader opens 64 pages of B2. The optimal common order opens 57 each of B0, B1 and B2, then 5 of B3. Totals are 320 and 432.](refinekv-mixed-state-rescoring-figures/06-grid.svg)

*Figure 6. After 427 openings, the common order continues into B3. The refreshed order spends its last seven reads finishing B2. In cache 2, the difference is 112 pages.*

If we had simply kept the original shared scores in order, the grid counts would have been 320, 384, 448 and 512. The common order in the table does better. It postpones the seven pages each group can spare.

## 8. Pay for the refresh

Fewer pages help only if the saving covers the extra work. Let's price the data transfers for one use of this shared cache.

Each row holds 128 key numbers and 128 value numbers, all two bytes apiece. That's 512 bytes per row. A page costs $32\times512=16{,}384$ bytes. Opening it once serves all six heads.

### The bill both readers start from

In the matched comparison, charge one initial ranking even to a reader handed the optimal list. Also charge the summaries, suffix, stored coefficients, page openings and final use of the representatives. If the fixed reader opens $K$ pages, its bill in bytes is

$$
F(K)=1{,}120{,}272+16{,}177K.
$$

Here is how to reconstruct that price. Start by budgeting for the summaries (541,712 bytes), suffix (512), coefficient writes (227,328), initial ranking (64,000) and final use of 512 representatives ($512\times560=286{,}720$). They add to 1,120,272.

For each page you open, add 16,384 bytes for its original rows and 353 to update the totals and mark the page open. Subtract 560 because you no longer need its representative at the end. The 560 covers a 512-byte mean value and six 8-byte masses. The net increase is $16{,}384+353-560=16{,}177$ bytes per opening. Since every additional page costs the same, the order with the smallest mean count has the smallest mean bill under these prices.

### What the extra ranking costs

The refreshed reader opens 320 pages. Start with $F(320)=6{,}296{,}912$ bytes, then add three charges.

| Extra work | Bytes |
|---|---:|
| Store one more 8-byte number per head on all 512 pages | 24,576 |
| Read that number on each of 320 openings, for six heads | 15,360 |
| Score the 256 remaining pages and pass along the new order | 32,256 |
| **Total extra** | **72,192** |

For the second ranking, each live page costs $6\times18$ bytes of score inputs and 16 bytes to pass on the score and page number. A scan of 512 open/closed flags adds 512 bytes. That's $256(108+16)+512=32{,}256$. The first ranking uses the same calculation with 512 live pages.

> **Predict 5.** Holding the refreshed reader at 320 pages, how many extra pages would the common reader have to open for the refresh to pay for itself? What happens in cache 0?

| Cache | Optimal common order | One refresh |
|---:|---:|---:|
| 0 | 6,296,912 B | 6,369,104 B |
| 1 | 7,332,240 B | 6,369,104 B |
| 2 | 8,108,736 B | 6,369,104 B |
| 3 | 9,144,064 B | 6,369,104 B |
| **Mean** | **7,720,488 B** | **6,369,104 B** |

In cache 0 the refresh **loses 72,192 bytes**. In cache 2 it saves $112\times16{,}177-72{,}192$, or **1,739,632 bytes**. Across the four caches it avoids 88 openings on average. The mean saving, as a percentage of the common reader's mean bill, is

$$
\frac{7{,}720{,}488-6{,}369{,}104}{7{,}720{,}488}
\approx17.50\%.
$$

### Give the fixed reader free planning

What if that first ranking shouldn't cost the fixed reader anything? Let's waive *everything* except its exact prompt-page reads. Even its suffix is free. Let it test for a stop after every single page. It still has to use one common order, open whole pages and pass the same certificate, with no information about the cache identity in advance.

We already found the best possible mean under those rules. Multiply by the raw page price.

$$
398.5\times16{,}384=6{,}529{,}024\text{ bytes}.
$$

The refreshed reader still pays its **entire** grid bill of 6,369,104 bytes. The fixed reader's raw prompt pages alone cost **159,920 bytes more** on average.

This smaller gap tells us how much the accounting matters. The estimates are for one query group with the summaries already built. We assume the running totals and weighted sum stay in fast memory between batches. The model leaves out internal sorting traffic, the final output write and hardware execution time. Saving bytes under these assumptions gives no guarantee of a faster language model.

## 9. How much work does changing an order take?

Updating the totals is cheap. Once an exact read tells us the page's gain, we add it to $Z$ and subtract the page's two coefficients from $M$ and $D$. That's three updates per head. In our example, opening one B2 page adds about 330.988 to head 2's mass and removes about 330.988 and 29.293 from its two allowances. We can check for a stop without sorting anything.

*Finding the next page* takes more thought. In our example we go through the whole remaining list just once. Suppose instead we want the highest-scoring page after **every** opening. Scanning 512 pages, then 511, then 510, and so on could take $512\times513/2=131{,}328$ page visits per head.

Here's a geometric way to avoid the repeated scans. Draw a dot for every closed page on a sheet of graph paper. Give each head its own sheet. The horizontal coordinate is the margin and the vertical coordinate is the mean-value coefficient. For example, on head 2's sheet all B2 pages sit at about $(331,29.3)$.

On one sheet, a page at $(x,y)$ scores

$$
\frac{x}{Z+M}+\frac{y}{Z}.
$$

Pages with the same score lie on a straight line. Slide that line toward higher scores. The last dot it touches is a winner. When $Z$ and $M$ change, the line can tilt, but **none of the dots moves**. We only remove the pages we open.

The [dynamic planar convex hull of Jacob and Brodal][hull] keeps track of the outer boundary of the dots as pages are removed. It can find a last dot in the requested direction quickly. Ask each head for a winner, compare the six scores and take the largest. On each sheet every dot scores at most that sheet's winning score. So the best of the six winners must also win across all six sheets. Remove the winning page's number from every sheet. For a batch of pages, keep the line directions fixed until the batch is selected, then update them for the next batch.

The [selection proof][selection] counts the work of building these structures and making all the choices. With $H$ heads and $P$ pages, the total is $O(HP\log(2+P))$ operations and $O(HP)$ storage. Roughly, each head pays a logarithmic amount of work per page over the entire run. This counts exact arithmetic and allows any winner in a tie. Computing the original coefficients, reading the rows and certifying the output have separate costs. The byte comparison above uses two ordinary rankings.

### Could we get the same benefit without new scores?

Yes, on these four inputs. After opening A in cache 2, pick the head with the largest remaining certificate. It's head 2. Look at **that head's initial order**. Among B pages, only B2 ever had a positive score on its sheet. Follow that list and you'll also stop at 320. The [head-switch replay][policies] finds that constructing just the chosen list on demand costs less than refreshing all six heads.

The switch uses the result of an exact read to choose a list. It falls outside the common-order comparison even if all six lists are prepared in advance. A summary that disclosed the light coordinate before reading A would also change the problem.

### What happens on decoder data?

Sometimes the certificate leaves no choice of pages to skip. In a [check on 96 Qwen decoder groups][packing], the original box certificate at the 5% limit required every page for **every possible order** when checked at 32 equally spaced stages, rounded up to whole pages. Here the number of pages varies by prompt. Off the grid, one group could leave a single page closed. The other 95 still needed all their pages.

A [separate check][threshold] asked whether every remaining individual score, in its original value units, could be at most 0.01 or 0.1. Repeated expansion to meet either threshold required every page on all 96 groups, even off the grid. That check uses the largest surviving raw score. Our certificate adds scores on each head. The published method applies its per-page threshold just once.

So what did the four caches settle? **On average over these four inputs, one refresh pays for itself against any order fixed before the first prompt-page read.** Whether recomputing scores can beat other ways of using feedback, or improve serving speed, remains open.

## 10. Reproduce the calculation

Use the [reviewed checkout][pin] with Python 3 and NumPy. From the repository root, run

```sh
python3 -B artifacts/kv-summary-sprint/replay_refinekv_quartet.py 16
```

The [script][quartet] builds the four inputs itself. Look for these lines or labels.

| Label | What to expect |
|---|---|
| `allowance, worst, mean` | `7 484 797/2` before grid rounding |
| `two` | 320 openings and 6,369,104 bytes in every cache |
| `serve_in_turn` | 320, 384, 432, 496 openings for the optimal common order |
| `fixed` | 320, 384, 448, 512 for the unchanged first ranking |

The printed raw mean of 6,529,536 bytes includes the 512-byte suffix. Subtract it to recover the free-planning comparison. To test the every-page stops, make a scratch copy of the script and replace `order.reshape(32, -1)` in `controls` with `order.reshape(-1, 1)`. Run it at scale 16 from the same directory. Expect 313, 370, 427 and 484 for `serve_in_turn`.

**What the proof does.** The bounds on the coefficients establish which sets pass. The nested prefixes give a lower bound for *every* common order. Trying a selection of lists on a computer could never establish that last claim.

**What the replay checks.** It compares the summaries byte for byte, checks the order before and after the refresh, and totals the charges in the [reader][reader]. It uses fractions to enclose the exponential weights between lower and upper bounds. From those endpoints it independently brackets the full attention answer and checks that the actual returned vector on each head lies within the claimed error. The numerical stop also accounts for rounding. The decimals in this guide are rounded for hand calculations. The proof uses strict inequalities checked with rational endpoints.

## Worked answers

### 1. Two extreme pairs

Replacing two zeros by +8 and −8 preserves the minimum, mean and maximum. We remove mass 2 and add $p+1/p\approx256.30907$. The gain is about 254.30907. With two such pairs the page mass is $32+2(254.30907)\approx540.62$. The representative still gives 32.

### 2. Two light heads

Heads 1 and 5 both use coordinate 1. Each sees just one extreme pair on every A page. Both give weight to the extreme pairs on B1. An exact read of one B1 page supplies both heads, so we pay for the page once.

### 3. Close enough and certified

With 56 pages open the error is about $0.86445-0.85841=0.00604$. With 57 it is about $0.86445-0.85918=0.00527$. Both are below 0.05. But at 56 open we still have $k=8$ closed. The bound is about

$$
16\left(\frac{330.988}{102{,}671.36}
+\frac{29.293}{100{,}023.45}\right).
$$

That gives 0.05627, which fails. At 57 open the bound falls to about 0.04922 and passes. To reconstruct either mixed answer, add $16(s-1/s)$ to the weighted sum and $n$ to the mass for each B2 page read, starting with the totals after A in Section 3. Divide the resulting sum by the resulting mass.

### 4. Three stops by 400

Starting from 256, add 57 four times to get 313, 370, 427 and 484. Three stops by 400 are impossible. After allowing 256 places for A you have 144 places left. Three B groups need $3\times57=171$ distinct places. No interleaving makes one B page count toward two different groups.

### 5. Paying for the second ranking

Four extra openings by the fixed reader cost $4\times16{,}177=64{,}708$ bytes, too little to cover 72,192. Five cost $5\times16{,}177=80{,}885$, enough. On the 16-page grid even one extra batch pays for the refresh. In cache 0 both readers open 320 pages, so the entire extra charge is a loss. Across the four caches the saving works out to $88\times16{,}177-72{,}192$, or **1,351,384 bytes** on average.

[question]: https://arxiv.org/html/2611.28171v1#S7
[eq4]: https://arxiv.org/html/2611.28171v1#S3.E4
[hull]: https://arxiv.org/abs/1902.11169
[pin]: https://github.com/robbiemu/sufficient-work/tree/8d78dd9f905dfb43501cac62c1177965d225de30
[quartet]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/artifacts/kv-summary-sprint/replay_refinekv_quartet.py
[reader]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/scripts/kv_refinekv_rescore.py
[selection]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/records/5a96fce4-672d-4b6d-9f38-6c8ec5a86be0.md
[policies]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/artifacts/kv-summary-sprint/policy_replay_v2.py
[packing]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/records/01c69cc2-2f07-4024-b069-c7d04c00fd0b.md
[threshold]: https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/artifacts/rekv-solve/mixed-selection/README.md
