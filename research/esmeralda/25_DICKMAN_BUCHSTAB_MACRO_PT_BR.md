# Etapa 25 — Cancelamento macroscópico de Vaughan via Dickman e Buchstab

10/12/2026. Continuação do commit 331ea3dfeff57fafccce3a9b595ca357e08e69ab, branch audit/esmeralda-riemann-etapa22. Demonstração em texto, incondicional para o resultado macroscópico. Não é prova de Legendre nem uma cota pontual no intervalo crítico. A aplicação do resíduo ao problema pela Etapa 17 continua condicional a RH. Originalidade científica não estabelecida.

## 1. Motivação e literatura

O crivo de Harman usa iterações de Buchstab para alcançar somas Tipo I e Tipo II e permite descartar contribuições com sinal favorável. Não permite presumir estimativas Tipo II na escala x^(1/2). Referências consultadas nesta rodada:

- K. Matomäki, exposição na seção 5.4 de https://content.preview.ems.press/assets/public/full-texts/books/262/online-pdf/978-3-98547-551-3.pdf#page=604 (trecho retornado na busca): Buchstab, métodos de crivo, distinção entre informação Tipo I e Tipo II.
- Baker, Harman e Pintz, The difference between consecutive primes, II (2001), https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf : o resultado do artigo usa estimativas de valores médios de polinômios de Dirichlet. Não se afirma que seus teoremas cubram a escala crítica.
- Encyclopedia of Mathematics, Dickman function, https://encyclopediaofmath.org/wiki/Dickman_function : equações de atraso e função de Buchstab.
- J. C. Lagarias, Euler's constant: Euler's work and modern developments, seção 3.6, Teorema 3.6.2, https://www.academia.edu/60479802/Euler_s_constant_Euler_s_work_and_modern_developments : relação clássica (1+omega_hat(s))*s*rho_hat(s)=1.

A relação entre Dickman e Buchstab é clássica; o objetivo aqui é derivar, sem suposição probabilística, sua aplicação ao limite macroscópico de um resíduo específico do projeto. A classificação de sinais da Etapa 24 mostra que não basta eliminar cada configuração negativa individualmente.

## 2. Proposição e objeto efetivamente estimado

Fixe 0<delta<=1/100, r=1-3delta/2 e 0<c<r. Escreva v=max(c,delta), A=r/c, U=(2-v)/c. Para l não quadrado, n(l)=floor(sqrt(l)), R_n=floor(n^r), V_n=floor(n^delta), e defina

    b_R(l)=sum_{d|l,d>R} mu(d) alpha_V(l/d),
    alpha_V(m)=sum_{p^j|m,p^j>V} log p.

Nos l livres de quadrados, alpha_V(m)=sum_{p|m,p>V} log p. O resíduo é zero para l primo. Defina a média SEM kernel das janelas completas no bloco

    M_N=(1/(3N²)) sum_{N²<l<4N², mu(l)^2=1, P^-(l)>n(l)^c}
                          b_{R_n}(l).

Como l livre de quadrados >1 não é quadrado, cada l pertence a exatamente uma janela aberta entre quadrados, e sum_{N<=n<2N}(2n+1)=3N².

**Proposição.** Se U>A, então incondicionalmente

    lim_{N->infty} M_N = B(c,r,delta)
      = -integral_A^U rho(u-1)/u * P(U-u) du,

onde P(t)=1+integral_1^t omega(s)ds para t>=1 e P(t)=1 para 0<=t<1. Se U<=A, o limite é zero. Em particular, para U>A,

    0 <= -B(c,r,delta) <= (1+U-A) rho(A)
                         <= (1+U-A)/floor(A)!.

Esta é uma média ASSINADA, sem W. A constante do limite pode ser muito pequena quando c é fixado pequeno. Não se afirma uma assíntota uniforme em c->0 ou um controle em todas as janelas. O kernel W da Etapa 17 varia dentro de cada janela; substituir W por 1 nesta média é uma decisão explícita para obter uma transferência macroscópica pelo PNT, não uma equivalência com o problema local.

## 3. Passagem rigorosa ao modelo contínuo

Expanda a definição de b_R: para l livre de quadrados, escreva l=d e p, com d>R_n, d,e livres de quadrados, p primo>V_n e os três fatores dois a dois coprimos. A contribuição é mu(d) log p. A condição P^-(l)>n^c impõe o corte a todos os fatores primos de d,e e a p. Como c é fixo e l<4N², o número de fatores primos é limitado por uma constante dependente de c.

Primeiro congele os cortes em N^r, N^delta, N^c. Cada conjunto de j primos distintos em d e k em e pode ser contado por tuplas ordenadas com fatores 1/j!,1/k!. Cada primo divisor de d dá um sinal -1. As medidas de reciprocais

    nu_N = sum_{N^c<p<=4N²} (1/p) delta_{log p/log N}

convergem fracamente no intervalo limitado relevante para f_c(t)dt, f_c(t)=1_{t>=c}/t. Segue de Mertens para os primos: em todo [a,b] contido em [c,2], a massa tende a log(b/a); os extremos móveis com fator multiplicativo constante são absorvidos por faixas de largura arbitrariamente pequena em t. A massa total é O_c(1), e os produtos cartesianos de um número fixo dessas medidas convergem fracamente.

Para d,e fixados, ponha h=d e, t=log h/log N. A soma do peso log p sobre o quinto fator (aqui um fator distinguido, não necessariamente o quinto em ordem) é

    theta(4N²/h)-theta(N²/h)

com o corte adicional p>N^v e a exclusão de p|h. Para t<=2-v-eps, com eps>0 fixo, o corte inferior de p é satisfeito e o PNT dá (3N²/h)(1+o(1)) uniformemente, pois N²/h>=N^(v+eps). Para t>=2-v+eps não há contribuição para N grande. Na faixa intermediária, a cota de Chebyshev dá O(N²/h). A exclusão de p|h custa no máximo O_c(log N) por tupla, que é o(N²/h) uniformemente na região em que p pode existir, pois h<=4N^(2-v) e v>0. Repetições entre primos de d e e (ou dentro de cada um) têm massa de reciprocais o(1), pela cota sum_{p>N^c} p^-2=o(1) e a massa total limitada. Isso justifica a passagem de tuplas ordenadas a conjuntos disjuntos.

A condição d>R equivale ao hiperplano de corte sum dos log-expoentes de d>r. O corte de p impõe sum dos log-expoentes de d e e<=2-v. Essas fronteiras têm medida nula nas componentes contínuas (d não é vazio). Os cortes reais dependentes de n(l) em [N,2N) diferem dos congelados em fatores multiplicativos limitados, e pisos não alteram essas conclusões. A discrepância está contida em faixas arbitrariamente estreitas em torno dos hiperplanos de corte ou da fronteira c. A massa absoluta dessas faixas, após normalizar por 3N², tende a zero quando eps->0, pela convergência fraca e a cota de Chebyshev anterior. Isso evita supor uma distribuição de primos em intervalos de comprimento sqrt(x).

Conclui-se que

    B = sum_{j>=1,k>=0} (-1)^j/(j! k!)
          integral_{x_i,y_i>=c,
                    sum x_i>r, sum x_i+sum y_i<=2-v}
                  prod(dx_i/x_i) prod(dy_i/y_i).

Os termos são finitos em número, pois j+k <= (2-v)/c. Esta integral é deduzida do PNT, não de uma hipótese de independência entre fatores. Na ausência da restrição sum x_i>r, a convolução formal dos dois sinais cancela todos os termos não constantes. Agora calculamos a cauda do corte.

## 4. Convolução exponencial e o sinal de Dickman

Reescale os log-expoentes por c, e escreva f(t)=1_{t>=1}/t. Defina medidas localmente finitas

    A_+ = delta_0 + sum_{j>=1} f^{*j}(t)dt/j!,
    A_- = delta_0 + sum_{j>=1} (-1)^j f^{*j}(t)dt/j!.

Cada soma tem finitos termos num compacto. Por identidade binomial A_-*A_+=delta_0. Para a parte contínua a_±(u) de A_±, multiplicar por u na convolução distribui u entre os fatores (simetria), e u f(u)=1_{u>=1}. Portanto

    u a_+(u)=A_+([0,u-1]),
    u a_-(u)=-A_-([0,u-1]), para u>=1,

e as densidades são zero em 0<u<1. A cumulativa C_-(u) de A_- vale 1 em [0,1]; para u>1, u C_-'(u)=-C_-(u-1). Pela unicidade da solução por intervalos sucessivos, C_-=rho, a função de Dickman. Em particular, a_-(u)=-rho(u-1)/u. A densidade a_+ satisfaz a equação de Buchstab, omega(u)=1/u em [1,2], u omega(u)=1+integral_1^{u-1}omega, e portanto é omega. Sua cumulativa é P.

Para tornar explícita a positividade de rho, a equação de atraso implica u rho(u)=integral_{u-1}^u rho(t)dt em u>=1: ambas as derivadas coincidem e os valores em 1 coincidem. Uma primeira raiz seria incompatível com a integral positiva precedente. Assim rho>0, e a equação de atraso mostra que é não crescente. Iterando rho(u)<=rho(u-1)/u obtemos rho(u)<=1/floor(u)!. Por sua equação, 0<=omega<=1 (indução por intervalos unitários), logo P(t)<=1+t. Portanto a integral da seção 3 equivale exatamente a

    B=integral_{A<u<=U} P(U-u) dA_-(u)
     =-integral_A^U [rho(u-1)/u] P(U-u) du.

A cota segue de P(U-u)<=1+U-A e integral_A^U rho(u-1)/u du=rho(A)-rho(U)<=rho(A). Isso prova a proposição sem hipóteses sobre RH.

## 5. Diagnóstico numérico, execução local real

    python research/esmeralda/dickman_buchstab_test.py --test
    python research/esmeralda/dickman_buchstab_test.py --macro

Seis testes passaram em 0.230 s no ambiente local. A versão discreta usa os coeficientes de exp(±sum_{j>=m} x^j/j). Por diferenciação de séries formais, j a_j=±C_{j-m}. Para o sinal negativo, a cumulativa possui série exp(sum_{1<=j<m}x^j/j), logo tem coeficientes não negativos; isso confirma exatamente os sinais da cauda e a inversão das convoluções. Os três testes da versão discreta usam frações racionais exatas; também se verificam coeficientes de fatores e pisos de potências racionais exatamente. Os testes contínuos usam quadratura flutuante, comparações de malhas e a solução inicial conhecida de Dickman/Buchstab. Não certificam o erro de quadratura ou as assíntotas.

Com delta=0.01 e r=0.985 (c ilustrativo, não necessariamente autorizado pela Etapa 17), malha 1/800:

| c | A | B aproximado | limite analítico de módulo (avaliado numericamente) |
|---:|---:|---:|---:|
|0.4|2.4625|-0.158354142391|1.26875|
|0.3|3.283333|-0.0439427913685|0.563888888889|
|0.25|3.94|-0.0117335863982|0.676666666667|
|0.2|4.925|-0.00115675473354|0.211458333333|
|0.125|7.88|-2.12884169385e-7|0.00161111111111|
|0.1|9.85|-2.65998079507e-10|2.79706790123e-5|
|0.0625|15.76|-2.77554033405e-20|1.24189939005e-11|
|0.05|19.7|-1.08059609446e-27|1.66878895506e-16|
|0.025|39.4|-3.90608284275e-70|1.99040272114e-45|

O cálculo das densidades de Dickman usa a equação integral positiva, evitando subtração de dois valores quase iguais na cauda. A precisão relativa dos números muito pequenos não é certificada. O limite fatorial é uma desigualdade analítica; seu valor flutuante é ilustrativo.

Experimento de fatoração por menor primo (crivo real até 4*512²=1.048.576). Cortes móveis exatos z=floor(n^(1/4)), R=floor(n^(197/200)), V=floor(n^(1/100)), peso W=1. A contagem é dos compostos livres de quadrados e rugosos no bloco, inclusive coeficientes nulos. Os logaritmos são flutuantes.

| N | contagem | parcela positiva/(3N²) | módulo da negativa/(3N²) | média assinada | mínimo por janela/H |
|---:|---:|---:|---:|---:|---:|
|32|854|0.274148675|0.442632606|-0.168483931|-0.392548178|
|64|2649|0.270441193|0.447703170|-0.177261977|-0.451166459|
|128|10297|0.330393213|0.478931837|-0.148538623|-0.423060017|
|256|43306|0.403859050|0.513147221|-0.109288171|-0.307580256|
|512|146683|0.402695427|0.512269250|-0.109573822|-0.308787023|

Os valores finitos ainda estão longe do limite para c=1/4. Não inferir convergência efetiva, nem extrapolar para parâmetros muito menores. A prova do limite usa PNT e convergência fraca, não as amostras. O código executado tem hash Git 95509c08d9a88f728668ccabe5895b9c5b108a36.

## 6. Avaliação e próximo passo

A proposição explica, quantitativamente, como as regiões negativas de cinco e mais fatores podem ser compensadas em bloco pelas regiões positivas. Não resolve a lacuna pontual: a média sem peso, mesmo muito pequena, é compatível com valores negativos grandes em uma pequena fração de janelas. Tampouco se pode deduzir a média com o kernel variável W apenas pelo PNT macroscópico. O resultado não prova que o resíduo da Etapa 22 seja menor que 0.4 H em cada n.

A investigação seguinte deve buscar uma transferência LOCAL dessa convolução, por exemplo controlar discrepâncias de somas multiplicativas em regiões de Harman onde seja possível agrupar fatores em um divisor de comprimento acessível. O cálculo das constantes de um crivo não resolve a falta das estimativas Tipo II. Não se deve afirmar novidade ou uma demonstração de Legendre com base apenas no presente cancelamento médio. A auditoria Lean de RH permanece tarefa distinta.

Nenhum merge, PR upstream ou alteração de main. Sem execução remota ou gasto externo iniciado. Prova em texto, não revisada independentemente nem formalizada em Lean.
