# Etapa 87 — Desequilíbrio dos cinco menores fatores e crivo por triplas no setor seis

12/12/2026. HEAD inicial c23ff668756836a29f4c28c04278cb32e736918c; lidas integralmente as etapas 84, 85 e 86 no HEAD, e conferido main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. A etapa 86 controlava o sinal negativo com o menor primo e uma condição sobre os três maiores. Aqui preservamos o desequilíbrio dos CINCO menores e obtemos seis divisores de três fatores com margem física suficiente para o crivo. Isso melhora de quadrática a quártica a ordem do majorante negativo junto à fronteira de rugosidade 4/15. Não depende de RH nem dos lemas 65/77; reutiliza a identidade elementar da etapa 86 e o crivo derivado na 84.

## 1. Coeficiente negativo sensível aos cinco menores

Conserve X=n², H=2n+1, B=(n+1)², W(t)=30v²(1-v)², v=(t-X)/H na janela, zero fora. Para t livre de quadrados com seis primos distintos p_1<...<p_6, escreva seus logs a<=b<=c<=d<=e<=f, T=a+b+c+d+e+f, L=T-f, x=c+d+e-f. Denote A(t)=sum_{h|t} lambda(h)(T-2log h)_+, A^- = max(0,-A). A etapa 86 fornece a identidade exata

    A=2[tau(x-2c)+tau(x-2d)+tau(x-2e)-tau(x)],
    tau(y)=max(0,min(2a,a+b-|y|)).

A identidade vale também para pesos positivos ordenados não necessariamente distintos. Revendo os sinais, A<0 implica x<c (se x>=c, |x-2c|<=|x|). Assim f>d+e. Além de A^-<=4a, provamos agora

    A^- <= min(4a, 4(2f-L)_+) = min(4a,8(T-3L/2)_+).       (1)

Se x<0, f>c+d+e implica 2f-L>c+d+e-a-b>=a; logo a cota 4a basta. Se 0<=x<c e A<0, tau(x)>0 e nenhuma das três parcelas tau(x-2r), r=c,d,e, pode atingir 2a: do contrário sua soma seria >=tau(x). Portanto tau(x-2r)=(a+b+x-2r)_+ >= a+b+x-2r, pois x-2r<0. Por outro lado tau(x)<=a+b-x (positivo). Subtraindo,

    A^- <= 2[(a+b-x)-3(a+b+x)+2(c+d+e)]
         = 8f-4L.

Se A>=0, (1) é trivial. Em particular, no suporte negativo,

    p_6^3 > t,  p_6 > p_4 p_5,  (p_1 p_2 p_3 p_4 p_5)^3 < t².  (2)

A primeira e a terceira são equivalentes, expressando f>L/2. A etapa 86 recupera-se relaxando L>=5a. O ganho é estrito: por exemplo os pesos (3,4,4,4,4,9) satisfazem as duas antigas condições T>15a/2 e f>d+e, mas violam f>L/2 e são excluídos por (1). Isso é um exemplo no modelo de pesos, não uma afirmação de massa aritmética. A família afiada de 86 (cinco pesos iguais, f=5a/2+h) continua atingindo (1).

## 2. Seis triplas com margem de crivo

Em cada t de sinal negativo, ponha p=p_1. Escolha quaisquer dois primos r<s entre p_2,p_3,p_4,p_5 e h=prs. Há exatamente SEIS escolhas. Por (2),

    t > p_1 p_2 p_3 (p_4 p_5)^2 >= p^3 (rs)^2 = p h².

Logo h sqrt(p)<sqrt(t)<n+1, e P^-(t/h)>p. A cota de (1), L>=3log p+log r+log s, implica, com B_n=2log(n+1),

    A^- <= 4log p g_n(p,r,s),
    g_n(p,r,s)=min(1,2(B_n-3(3log p+log r+log s)/2)_+/log p).

Cada uma das seis triplas satisfaz essa desigualdade. Somando as seis e dividindo por seis, e descartando o filtro (t,Q)=1 apenas em majorante não negativa, obtemos

    N_6(n,z;Q) <= (2/3) sum_{z<p<r<s, p^(3/2)rs<=n+1}
                  log p g_n(p,r,s) sum_{v:P^-(v)>p} W(prsv).   (3)

As variáveis externas são primos. N_6 é a massa ponderada negativa de seis fatores livres de quadrados na janela, rugosos acima de z e coprimos com Q. (3) não utiliza estimativas sobre marginais de grandes primos.

Aplique a forma de crivo de Selberg explicitamente derivada na etapa 84, com D=floor(p^alpha), agora 0<alpha<1/4. Para h=prs, integração dos superníveis intervalares de W dá

    sum_{v:P^-(v)>p} W(hv) <= H/[h G(D)] + O(p^(2alpha)),
    G(D)=sum_{k<=D} mu²(k)/phi(k)=log D+O(1).

O custo dos erros para P<=p<2P é O((n+1)P^(2alpha-1/2)log(2P)): cada h é um inteiro <=(n+1)/sqrt(P), determina sua tripla ordenada unicamente e g_n<=1. A soma diádica converge, pois 2alpha<1/2. Portanto, uniformemente em n>=2,z>=2,Q,

    N_6/H <= (2/3)[1/alpha+O_alpha(1/log z)]
               sum_{z<p<r<s, p^(3/2)rs<=n+1} g_n(p,r,s)/(prs)
              + O_alpha(z^(2alpha-1/2)log(2z)).              (4)

A constante no primeiro O pode ser tomada positiva. O nível menor do crivo é compensado pelo ganho de dimensão junto à fronteira. A cota (4) vale também para z variável, mas não afirmamos que seja melhor do que a etapa 86 para todo z; pode-se tomar o mínimo das duas.

## 3. Majorante integral e ganho de ordem

Fixe rho>0 e z=n^rho. Escreva u=log p/log n, v=log r/log n, w=log s/log n. O limite de g_n é

    g(u,v,w)=min(1,(4-9u-3v-3w)_+/u).

Convergência uniforme em compactos de u>=rho. A soma de (4) converge ao integral de g contra du/u dv/v dw/w na região rho<=u<=v<=w, 3u/2+v+w<=1. Justificativa: soma parcial de sum_{p<=x}log p/p=log x+O(1) dá convergência fraca da medida de recíprocos de primos em compactos de expoentes positivos; produtos de três medidas convergem, fronteiras lineares e diagonais têm medida limite zero. A região é compacta, e log(n+1)/log n->1 permite sanduíche. Primeiro n->infinito para alpha fixo, depois alpha sobe a 1/4. Logo

    limsup_{n->infinito} sup_Q N_6(n,n^rho;Q)/H
       <= (8/3) integral_{rho<=u<=v<=w, 3u/2+v+w<=1}
                       g(u,v,w) du dv dw/(uvw).              (5)

Por g=0 quando u>=4/15, não há contribuição além desse ponto. Para 0<rho<4/15 ponha h0=4/15-rho. Descarte a restrição 3u/2+v+w<=1 apenas no majorante positivo. Para u=4/15-h, v=u+x, w=u+y, a região positiva satisfaz 0<=x<=y, x+y<5h; g<= (15h-3x-3y)/u. Como u,v,w>=rho, a integral em (5) é majorada por rho^(-4) vezes

    integral_0^h0 dh integral_{0<=x<=y,x+y<=5h}
                         (15h-3x-3y) dx dy
      = (125/16) h0^4.

A igualdade segue de integrar sobre s=x+y, com comprimento s/2: integral_0^(5h) (15h-3s)s/2 ds=(125/4)h³. Consequentemente

    limsup sup_Q N_6/H <= (125/6) ((4/15-rho)/rho)^4.        (6)

O majorante da etapa 86 tem ordem quadrática junto a 4/15 (seu integrando é linear na distância, com log não nulo na fronteira). (6) é de ordem quártica. Em rho=1/4, (6) dá 1/2430 < 0,000412, sem quadratura numérica. Não é uma cota inferior para a massa real nem uma melhoria da contribuição global E_Q.

## 4. Fonte e testes

Fonte primária consultada e visualmente conferida nesta rodada: A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), pp.305–313, p.305, eq. (1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . O crivo adaptativo e sua normalização são reutilizados da etapa 84; não há novo pressuposto analítico de distribuição pontual de primos.

Executado efetivamente o corpo run de six_factor_triple_sieve_test.js em V8, antes da publicação do mesmo código em 0b19090f8619ce5cdf8adb383d7685e7883fbdc1; leitura posterior do arquivo confirmou igualdade integral. Saída:
{"integerVectors":100947,"negativeVectors":4357,"oldSupportExcluded":149,"integerTriples":26142,"physicalWindows":41,"windowIntegers":82000,"physicalSextuples":4177,"physicalNegative":298,"physicalTriples":1788,"exactDivisorTerms":133664}.

Os pesos inteiros são todos os seis pesos ordenados de 1 a 18; 149 vetores satisfazem as duas condições antigas mas não f>L/2. O cálculo do coeficiente soma diretamente os 64 termos, sem usar a identidade trapezoidal na implementação. Nas 41 janelas n=200,240,...,1800 e 4000 configurações adicionais determinísticas de primos distintos (podem repetir entre configurações), o teste representa exp(A) como razão de BigInts, compara divisores por d²<t e verifica (1), (2) e a margem h²p<t e a cota de cada tripla por produtos inteiros. Nenhuma comparação de logs flutuantes; não testamos o limite de crivo ou a integral assintótica experimentalmente, nem executamos Lean ou Node separadamente.

Decisão: explorar a capacidade negativa por triplas físicas, não elevar artificialmente a rugosidade da redução assinada. O novo resultado é incondicional em relação a RH e não usa 65/77, mas a aplicação ao setor residual ainda requer uma redução assinada válida. Não obtivemos melhora de quadrados próprios, controle em baixa rugosidade suficiente para E_Q/H<2, limiar efetivo da assíntota, verificação independente ou originalidade científica. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
