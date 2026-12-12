# Etapa 78 — Eliminação assinada de padrões inteiros de fatores pequenos

12/12/2026. HEAD de partida 69d77d8770a3ee3ec85cf21c0e361b441f7f504a. Lidas as etapas 75–77 (diffs dos commits). Resultado dedutivo a partir da estimativa L1 da etapa 77, portanto sem hipótese de RH, mas dependente da validade daquela estimativa e de seu lema de fases da etapa 65, não reprovado independentemente aqui. A nova entrada externa é o teorema de Shiu para funções multiplicativas não negativas. Mudança deliberada: substituir a tentativa de majorar E_Q por setores positivos por um controle de variação total das massas ASSINADAS de padrões inteiros de fatores pequenos. Não se reivindica novidade científica.

## 1. Enunciado

Conserve X=n², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H em [0,1], zero fora, A_j(t) da etapa 77 (j=0,1), delta=10^(-7). Seja A>0 fixo, C=4A+100, k=ceil(C log log n) e

    z = n^(delta/(2 C log log n)).

Seja P qualquer subconjunto dos primos <=z, mesmo escolhido após observar a janela. Defina S(t)={p em P:p|t}. Para cada S subconjunto de P, defina a massa assinada

    m_j(S) = sum_{S(t)=S, (t,Q)=1} mu²(t) W(t) A_j(t).

Uniformemente em P e 1<=Q<=n^delta, vale

    sum_{S != vazio} |m_j(S)| <<_A H/(log n)^A.                (1)

Em particular, a soma centrada com a condição exata P^-(t)>z (P=todos os primos <=z) difere da soma sem essa condição por O_A(H/log^A n). Ao contrário do suporte linear da etapa 77, aqui o indicador completo de rugosidade é tratado. O corte z cresce mais rápido que qualquer potência fixa de log n, mas é n^o(1), não uma potência fixa de n. A constante pode depender de A.

## 2. Truncamento com coeficientes controlados

Para qualquer função real ou complexa F sobre os subconjuntos de P, |F|<=1, escreva

    c(D)=sum_{U subseteq S_D} (-1)^(|S_D|-|U|) F(U),

onde S_D é o conjunto de primos de D, D livre de quadrados e suportado em P. Por inversão finita de Möbius, F(S(t))=sum_{D|t, D suportado em P} c(D), e |c(D)|<=2^omega(D). Trunque a omega(D)<=k, obtendo F_k(t). Se omega_P(t)<=k, F_k(t)=F(S(t)) exatamente. Para n suficientemente grande, k<=2 C log log n, então todo D no truncamento satisfaz D<=z^k<=n^delta. A contribuição centrada de F_k(t)-F(vazio) é, por etapa 77,

    <= 2^k sum_{2<=D<=n^delta} |B_j(D,Q)|
    <<_A H (log n)^(C log 2) exp(-c sqrt(log n))
    = o_A(H/log^A n).

O teto de k produz no máximo fator 2. O termo constante é precisamente c(1)=F(vazio). Não se usa majorante pontual de F por F_k, que seria inadequada para a medida assinada.

## 3. Cauda absoluta: controle em duas etapas

Se r=omega_P(t)>k, então

    |F(S(t))-F_k(t)| <= 1+sum_{i<=k} binom(r,i) 2^i <= 2*3^r.

Seja N_exc a contagem de inteiros da janela aberta com r>k, sem exigir mu² ou coprimalidade. Cada um possui divisor D produto de k primos distintos de P. Para n grande, D<=n^delta<H. Contagem por pisos dá <=H/D+1<=2H/D. Logo

    N_exc <= 2H sum_{D produto de k primos de P} 1/D
           <= 2H (sum_{p<=z}1/p)^k/k!
           <= 2H (2e log log n/k)^k
           <= 2H exp(-k) <= 2H (log n)^(-C).

Usamos Mertens para primos, z<=n, Stirling na forma k!>=(k/e)^k e C>=100>2e². Nenhuma hipótese de distribuição de primos na janela. O erro da cauda não é obtido por multiplicar a contagem pela cota máxima de tau(t); isso perderia a economia.

No suporte mu²(t), |A_j(t)|<=tau(t) max(1,log t)<=O(log n) 2^omega(t), pois d<=n e t>d², e |W|<=15/8. Assim a massa absoluta do erro é

    << log n sum_{t excepcional} 6^omega(t)
    <= log n * N_exc^(1/2) * (sum_{X<t<=X+H}36^omega(t))^(1/2).

Pelo teorema de Shiu, para f(t)=36^omega(t), a última soma é O(H(log n)^35). Verificação das hipóteses: f multiplicativa não negativa, f(p^a)=36<=36^a; para cada eps>0, f(t)<=C_eps t^eps, separando os finitos primos p com p^eps<36; tome módulo 1, classe 0, alpha=beta=1/4, x=(n+1)^2, y=H, de modo que 1<y^(1-alpha) e x^beta<y<=x para n grande. O teorema dá H/log x exp(sum_{p<=x}36/p), que é O(H(log n)^35) por Mertens. Portanto o erro é

    O_A(H (log n)^(37/2-C/2)) = o_A(H/log^A n).

O expoente 37/2 inclui o log do kernel A_1. A estimativa usa o momento sobre TODOS os inteiros da janela, logo permanece uniforme em P,Q. Os quadrados próprios não foram avaliados: mu² os remove antes do argumento.

Referências verificadas: P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161, https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/ . A versão original acessível em prévia textual não expôs o teorema completo; eudml.org/doc/152201 falhou. O enunciado integral e as hipóteses foram conferidos visualmente no Teorema A, p.1 do artigo de Paul Pollack, Nonnegative multiplicative functions on sifted sets, and the square roots of -1 modulo shifted primes, https://www.pollack-math.net/brunmultiplicative4.pdf . Não se afirma ter conferido visualmente o original de Shiu. Trata-se de resultado clássico incondicional, não de uma nova demonstração do teorema.

## 4. Consequência para E_Q

As seções 2–3 provam, uniformemente para toda F de norma sup <=1,

    |sum_S m_j(S) F(S) - F(vazio) sum_S m_j(S)| <<_A H/log^A n.

Escolha F(vazio)=0 e F(S)=sgn m_j(S) nos outros padrões (zero onde a massa é zero). Obtém-se (1) por dualidade finita, mesmo quando F depende da janela. Não há fator igual ao número de padrões no erro. Para j=1, todo primo da janela tem padrão vazio (z<n), e todo composto livre de quadrados de paridade ímpar tem A_1=0, conforme a identidade das etapas 35 e 77. Assim (1) é uma cota sobre as massas assinadas da parcela física par E_Q^sf, em padrões não vazios. Em especial,

    E_Q^sf = E_{Q, P^->z}^sf + O_A(H/log^A n).

Isso elimina a necessidade de estimar separadamente os setores que contêm fatores <=z, no nível agregado assinado. NÃO afirma que a massa absoluta termo a termo seja pequena, nem que os semiprimos isolados cancelem. O setor rugoso restante pode ter muitos fatores: 2 log n/log z = O_A(log log n), ainda crescente. Também não se obtém a cota E_Q/H<2. Para z=n^eta fixo, k fica limitado, enquanto sum 1/p cresce como log log n; a cauda desta prova deixa de ser pequena. Não há nova cota para R_Q (quadrados próprios). Dependência lógica da etapa 77 e do lema 65 permanece; revisão independente, limiar efetivo, certificação Lean, originalidade e Legendre/RH não estabelecidos.

## 5. Testes executados

Arquivo pattern_signed_sieve_test.js: corpo run executado em V8 antes da publicação, retornou {"windows":41,"marginals":62976,"inversion":188928,"truncation":755712,"aggregates":2952,"union":6642,"projections":1005}. Crivo SPF até 16384, j=0,1, Q=1,6,35; 8 primos fixos, cortes k=1,2,3,4; pesos W com denominador comum suprimido, log substituído por peso inteiro completamente aditivo (p%13+1). Testes em BigInt: marginais reconstruídas por padrões; inversão e limites dos coeficientes; truncamento e erro pontual; expansão agregada e cota do erro ponderado; dualidade L1; contagem de múltiplos e união. Projeções ímpares compostas conferidas separadamente. A escala real do z assintótico não é atingida; testes são de identidades e desigualdades finitas, não validação numérica do teorema assintótico. Nenhum build remoto oneroso, merge ou PR.
