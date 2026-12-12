# Etapa 79 — Corte por produto e cauda de Rankin na eliminação assinada de padrões

12/12/2026. Base lida e confirmada: f8a1ca89e6f4976f8b03bdb97d49ccf423abadbd, etapas 76–78. Resultado dedutivo da estimativa L1 da etapa 77, dependente da validade do lema interno da etapa 65. Não pressupõe RH; não houve nova verificação independente desse lema. A melhora é assintótica, não uma cota global decisiva de E_Q.

## 1. Enunciado

Conserve X=n², H=2n+1, W(t)=30v²(1-v)² com v=(t-X)/H em [0,1], A_j(t)=sum_{d|t,d<=n} mu(d)L_j(t,d), L_0=1, L_1=log(t/d²), delta=10^(-7). Na janela aberta todos os termos são bem definidos e W é zero nos extremos. Para qualquer A>0 fixo, ponha C=4A+100, L=log log n e, para n suficientemente grande,

    R=n^delta, k=ceil(C L),
    z=n^(delta log L/(4 C L)).

Para qualquer subconjunto P dos primos <=z, S(t)={p em P:p|t}, e 1<=Q<=n^delta, escreva

    m_j(S)=sum_{S(t)=S,(t,Q)=1} mu²(t) W(t) A_j(t).

Então

    sum_{S != vazio} |m_j(S)| <<_A H/(log n)^A.       (1)

A etapa 78 obtinha o mesmo erro com z_old=n^(delta/(2 C L)). A razão log z/log z_old = (log L)/2 tende a infinito. Em particular o limite elementar para omega(t) no setor rugoso livre de quadrados desce de O_A(L) a O_A(L/log L). Esse ganho não equivale a uma potência fixa de n.

## 2. Dois cortes simultâneos

Para F sobre os padrões com |F|<=1, use a inversão finita da etapa 78: c(D)=sum_{U subseteq S_D} (-1)^(omega(D)-|U|) F(U), para D livre de quadrados suportado em P. Portanto |c(D)|<=2^omega(D), c(1)=F(vazio). Agora retenha apenas D<=R E omega(D)<=k, não apenas o segundo critério. Seja F_*(t) a soma truncada sobre D|t. Escreva M(t)=prod_{p em S(t)}p e r(t)=|S(t)|. Se M(t)<=R e r(t)<=k, F_*(t)=F(S(t)) exatamente. Sempre |F(S(t))-F_*(t)|<=2*3^r(t). Não existe hipótese de sinal da massa aritmética.

Pela etapa 77, a soma centrada de F_*(t)-F(vazio) é limitada por

    2^k sum_{2<=D<=R}|B_j(D,Q)| << H 2^k exp(-c sqrt(log n))
      = o_A(H/log^A n).

O segundo corte é indispensável para o orçamento desta prova: usar apenas D<=R e a cota trivial 2^omega(D) não garante absorção pelo erro exponencial da etapa 77.

## 3. Cauda do produto: testemunha curta e Rankin

Se M(t)>R, ordene os primos de S(t) de qualquer modo, e multiplique até que o produto D exceda R/z pela primeira vez. Antes da última multiplicação o produto era <=R/z e o último primo <=z. Portanto R/z<D<=R, D|t e D é livre de quadrados, suportado em P. Isso permite contar a exceção por divisores curtos mesmo quando M(t) é muito maior que R.

Como R<H, a contagem por pisos de múltiplos na janela é <=H/D+1<=2H/D. Denote N_prod a quantidade de inteiros excepcionais (sem impor Q ou mu²). Para qualquer theta>0,

    N_prod <= 2H sum_{R/z<D<=R, D suportado em P, mu²(D)=1} 1/D
           <= 2H (R/z)^(-theta) prod_{p<=z}(1+p^(theta-1)).

O segundo passo é Rankin: D^theta>(R/z)^theta, depois estenda a soma positiva a todos os produtos de primos distintos <=z. Não se contam múltiplos com D>H; a extensão ocorre apenas no somatório de reciprocais.

Tome s=(log L)/2, theta=s/log z e u=log R/log z=4 C L/log L. Pelas estimativas clássicas de Mertens sum_{p<=z}1/p=log log z+O(1) e sum_{p<=z}log p/p=O(log z),

    sum_{p<=z} p^theta/p
      <= L+O(1)+theta exp(s) sum_{p<=z}log p/p
      <= L+O(1+s exp(s))=L+o(L).

Aqui exp(x)-1<=x exp(s) para 0<=x<=s. Usando log(1+a)<=a e theta log(R/z)=s(u-1)=2CL-s,

    N_prod <= 2H exp(-(2C-1)L+o(L)) << H exp(-CL).

As constantes não dependem do subconjunto P, nem da janela ou de Q. Esta é uma estimativa de contagem pontual incondicional, independente da etapa 77.

Para a segunda exceção, r(t)>k mas M(t)<=R, qualquer escolha de k primos de S(t) produz D<=R. A mesma contagem por pisos, estendida apenas na soma de reciprocais, dá

    N_count <= 2H (sum_{p<=z}1/p)^k/k!
            <= 2H (2eL/k)^k <= 2H exp(-CL),

pois C>=100>2e². O número total N_exc de inteiros nos quais F_* pode diferir de F é O(H exp(-CL)).

## 4. Cauda ponderada, dualidade e E_Q físico

No suporte mu²(t), temos |A_j(t)|<< log n * 2^omega(t) e |W|<=15/8. O erro absoluto agregado devido às exceções é

    << log n sum_{t excepcional} 6^omega(t)
    <= log n N_exc^(1/2) (sum_{X<t<=X+H}36^omega(t))^(1/2)
    << H (log n)^(37/2-C/2) = o_A(H/log^A n).

Para o último passo, use Shiu para f(t)=36^omega(t). As hipóteses são verificadas como na etapa 78: f multiplicativa não negativa, f(p^a)=36<=36^a, f(t)<<_eps t^eps, x=(n+1)^2, y=H, módulo 1, classe 0, alpha=beta=1/4. O momento é O(H(log n)^35). F não precisa ser escolhida antecipadamente, e o erro absoluto independe de F. Nenhuma variável multiplicativa com valor crescente em primos foi introduzida no teorema de Shiu.

Some os erros, e escolha F(vazio)=0, F(S)=sgn(m_j(S)), com valor zero para massas nulas. Isso prova (1). Para j=1 e P contendo todos os primos <=z, os primos da janela têm padrão vazio, e a projeção ímpar composta livre de quadrados se anula pela identidade de pareamento dos divisores (etapas 35 e 77). Logo

    E_Q^sf = E_{Q,P^->z}^sf + O_A(H/log^A n),

com o novo z. No setor restante, omega(t)<=log((n+1)^2)/log z=O_A(L/log L). Não é lícito inferir que cada setor de semiprimos ou de quatro fatores cancele isoladamente. O método não permite z=n^eta para eta>0 fixo: com u constante, a presente estimativa não gera a economia de log exigida para o momento ponderado. Não demonstramos que esse obstáculo seja intrínseco a outros métodos.

## 5. Referências e verificações

P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161, https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/. A ficha do artigo e a prévia textual foram consultadas, não o teorema original integral. Conferi visualmente nesta rodada o Teorema A na p.1 de P. Pollack, Nonnegative multiplicative functions on sifted sets, and the square roots of -1 modulo shifted primes, https://www.pollack-math.net/brunmultiplicative4.pdf, que reproduz o enunciado e as hipóteses de Shiu. F. Mertens, Ein Beitrag zur analytischen Zahlentheorie, J. reine angew. Math. 78 (1874), 46–62, DOI 10.1515/crll.1874.78.46; a ficha bibliográfica e as formulações clássicas foram consultadas, mas o texto original em https://eudml.org/doc/148244 não abriu. Para a nova cauda só se requerem as duas estimativas clássicas enunciadas acima; a segunda segue também por somação parcial da estimativa elementar de Chebyshev. A primeira já era usada na etapa 78.

O código product_cutoff_signed_sieve_test.js foi executado em V8 antes da publicação do commit 7497cf06ce63325aa0bde7cf2fdc3a037a532bc9. Retornou exatamente {"windows":41,"configurations":656,"crossingWitnesses":12576,"truncation":209920,"unionBounds":1312,"weightedBounds":1312,"dualityChecks":656,"rankinChecks":1968}. Testes em n=20,23,...,140, sete primos, quatro limites de produto R e quatro limites de cardinalidade k. Verifica testemunhas R/17<D<=R, contagem de múltiplos por pisos, inversão, exatidão nos padrões bons, erro pontual, expansão agregada e dualidade. Pesos BigInt com denominador comum de W omitido e log substituído por peso completamente aditivo inteiro p%13+1; somente j=1 e Q=1 nas experiências, embora o argumento teórico cubra ambos j e todos os Q admissíveis. A desigualdade de Rankin foi testada em ponto flutuante para theta=1/4,1/2,1. Não se afirma que os R finitos satisfaçam R<H, nem que os testes estejam na escala de z assintótico; as contagens finitas usam pisos exatos. O argumento teórico usa R<H. Não houve certificação Lean, validação independente ou reivindicação de novidade.

Não se obteve nova cota dos quadrados próprios, nem E_Q/H<2 com margem fixa, nem limiar efetivo. Legendre e RH permanecem em aberto. A decisão metodológica desta rodada foi conservar a norma L1 e substituir o truncamento por cardinalidade isolada por um truncamento por produto e cardinalidade, com cauda de Rankin. A dependência das etapas 77 e 65 permanece. Sem merge, PR, build remoto oneroso ou despesa externa.
